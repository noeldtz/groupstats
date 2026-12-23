# Simulated survival data: x raises the hazard, noise does not; competing events
# "relapse" and "death" (status factor, censoring level first)
sim_surv <- function(n = 80, seed = 1) {
  set.seed(seed)
  x <- stats::rnorm(n)
  t <- stats::rexp(n, rate = 0.3 * exp(0.9 * x))
  cens <- stats::runif(n, 0, 6)
  time <- pmin(t, cens)
  event <- as.integer(t <= cens)
  cause <- ifelse(event == 1, ifelse(stats::runif(n) < 0.6, "relapse", "death"), "censored")
  data.frame(id = seq_len(n), x = x, noise = stats::rnorm(n),
             grp = sample(c("A", "B", "C"), n, replace = TRUE),
             time = time, event = event,
             status = factor(cause, levels = c("censored", "relapse", "death")))
}

to_long <- function(d, vars) {
  do.call(rbind, lapply(vars, function(v) data.frame(id = d$id, variable = v, value = d[[v]],
                                                     time = d$time, event = d$event, status = d$status)))
}

test_that("uni_cph_num matches a direct Cox fit with a likelihood-ratio p-value", {
  d <- sim_surv()
  res <- suppressMessages(uni_cph_num(to_long(d, c("x", "noise")), var_col = "variable", val_col = "value",
                                      time_col = "time", status_col = "event"))
  expect_equal(nrow(res), 2)
  fit <- survival::coxph(survival::Surv(time, event) ~ scale(x), data = d)
  r <- res[res$variable == "x", ]
  expect_equal(r[["hazard ratio (exp(coef))"]], unname(exp(stats::coef(fit))), tolerance = 1e-6)
  expect_equal(r[["p-value"]], unname(summary(fit)$logtest["pvalue"]), tolerance = 1e-6)
  expect_equal(res$p_adjusted_fdr, stats::p.adjust(res[["p-value"]], "fdr"))
  expect_equal(r$p_method, "LRT")
})

test_that("uni_cph_num with competing risks adds the other model as fg_* columns", {
  d <- sim_surv()
  res <- suppressMessages(uni_cph_num(to_long(d, "x"), var_col = "variable", val_col = "value",
                                      time_col = "time", status_col = "status",
                                      competing_method = "cause_specific", event_of_interest = "relapse"))
  expect_true(all(c("fg_hazard ratio (exp(coef))", "fg_p-value") %in% names(res)))
  cs <- survival::coxph(survival::Surv(time, status == "relapse") ~ scale(x), data = d)
  expect_equal(res[["hazard ratio (exp(coef))"]], unname(exp(stats::coef(cs))), tolerance = 1e-6)
})

test_that("uni_cph_cat uses Firth's regression for a category without events", {
  d <- sim_surv()
  d$grp <- ifelse(d$event == 0 & seq_len(nrow(d)) %% 2 == 0, "none", "some")
  res <- suppressMessages(suppressWarnings(
    uni_cph_cat(to_long(d, "grp"), var_col = "variable", val_col = "value", time_col = "time",
                status_col = "event", baseline_group = "some")))
  expect_equal(res$estimation, "Firth")
  expect_true(is.finite(res[["hazard ratio (exp(coef))"]]))
})

test_that("uni_logr_cat matches survdiff", {
  d <- sim_surv()
  res <- suppressMessages(uni_logr_cat(to_long(d, "grp"), var_col = "variable", val_col = "value",
                                       time_col = "time", status_col = "event"))
  sd <- survival::survdiff(survival::Surv(time, event) ~ grp, data = d)
  expect_equal(res[["p-value"]], stats::pchisq(sd$chisq, length(sd$n) - 1, lower.tail = FALSE), tolerance = 1e-6)
})

test_that("uni_gray_cat tests the event of interest and ignores empty event levels", {
  skip_if_not_installed("tidycmprsk")
  d <- sim_surv()
  d$status <- factor(d$status, levels = c("censored", "relapse", "death", "other"))   # "other" is empty
  res <- suppressMessages(uni_gray_cat(to_long(d, "grp"), var_col = "variable", val_col = "value",
                                       time_col = "time", status_col = "status", event_of_interest = "relapse"))
  d$status <- drop_empty_event_levels(d$status)
  g <- tidycmprsk::glance(tidycmprsk::cuminc(survival::Surv(time, status) ~ grp, data = d))
  idx <- which(unlist(g[grep("^outcome_", names(g))]) == "relapse")
  expect_equal(res[["p-value"]], g[[paste0("p.value_", idx)]])
  expect_equal(res, suppressMessages(uni_gray_cat(to_long(d, "grp"), var_col = "variable", val_col = "value",
                                                  time_col = "time", status_col = "status", event_of_interest = 1)))
})

test_that("calc_followup_metrics gives the reverse Kaplan-Meier median", {
  d <- sim_surv()
  res <- calc_followup_metrics(d, time_col = "time", status_col = "status")
  rkm <- summary(survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = d))$table
  expect_equal(res$reverse_km_median, round(unname(rkm["median"]), 1))
  expect_equal(res$n_events, sum(d$event))
  d$status2 <- factor(ifelse(d$event == 1, "Event_occurred", "Event_free"))
  expect_error(calc_followup_metrics(d, time_col = "time", status_col = "status2"), "censored_level")
  res2 <- calc_followup_metrics(d, time_col = "time", status_col = "status2", censored_level = "Event_free")
  expect_equal(res2$reverse_km_median, res$reverse_km_median)
})

test_that("calc_followup_metrics gives the cumulative incidence of the event of interest", {
  skip_if_not_installed("tidycmprsk")
  d <- sim_surv()
  res <- calc_followup_metrics(d, time_col = "time", status_col = "status", event_of_interest = "relapse",
                               timepoints = 2, time_unit = "years", unit = "years")
  tb <- tidycmprsk::tidy(tidycmprsk::cuminc(survival::Surv(time, status) ~ 1, data = d), times = 2)
  expect_equal(res$cuminc_2years_pct, round(100 * tb$estimate[tb$outcome == "relapse"], 1))
})

test_that("covariate_effect_cph compares adjusted with unadjusted hazard ratios", {
  d <- sim_surv()
  d$age <- d$x + stats::rnorm(nrow(d), sd = 0.5)
  res <- suppressMessages(covariate_effect_cph(d, var = "x", covars = "age", time_col = "time",
                                               status_col = "event", test_interaction = FALSE))
  expect_true(all(c("pct_change_HR", "potential_confounder") %in% names(res)))
  expect_equal(nrow(res), 2)
})

test_that("event helpers", {
  st <- factor(c("censored", "relapse", "death"), levels = c("censored", "relapse", "death", "other"))
  expect_equal(resolve_event_of_interest(st, 2), "death")
  expect_equal(resolve_event_of_interest(st, "relapse"), "relapse")
  expect_error(resolve_event_of_interest(st, "censored"), "not an event level")
  expect_equal(event_indicator(st, "cause_specific", "relapse"), c(0L, 1L, 0L))
  expect_equal(levels(drop_empty_event_levels(st)), c("censored", "relapse", "death"))
  u <- unscaled_hr(coef = log(2), ci_lower = 1.5, ci_upper = 3, sd = 2)
  expect_equal(u$HR_unscaled, sqrt(2))
})

test_that("uni_cph_num corrects within each value of p.adj.by", {
  d <- sim_surv()
  long <- rbind(cbind(to_long(d, c("x", "noise")), day = 0), cbind(to_long(d, c("x", "noise")), day = 7))
  res <- suppressMessages(uni_cph_num(long, var_col = c("variable", "day"), val_col = "value",
                                      time_col = "time", status_col = "event", p.adj.by = "day"))
  for (dd in c(0, 7)) {
    r <- res[res$day == dd, ]
    expect_equal(r$p_adjusted_fdr, p.adjust(r[["p-value"]], "fdr"))
  }
})

test_that("uni_logr_cat and uni_gray_cat leave out variables with too few events", {
  d <- sim_surv()
  long <- to_long(d, "grp")
  few <- long[long$id <= 12, ]
  few$variable <- "grp_small"
  both <- rbind(long, few)
  n_small <- sum(few$event == 1)
  res <- suppressMessages(uni_logr_cat(both, var_col = "variable", val_col = "value", time_col = "time",
                                       status_col = "event", min_events = n_small + 1))
  expect_equal(as.character(unique(res$variable)), "grp")
  expect_message(uni_logr_cat(both, var_col = "variable", val_col = "value", time_col = "time",
                              status_col = "event", min_events = n_small + 1), "fewer than")
  skip_if_not_installed("tidycmprsk")
  expect_error(uni_gray_cat(both, var_col = "variable", val_col = "value", time_col = "time",
                            status_col = "status", event_of_interest = NULL, min_events = 5), "event_of_interest")
  n_small_rel <- sum(few$status == "relapse")
  g <- suppressMessages(uni_gray_cat(both, var_col = "variable", val_col = "value", time_col = "time",
                                     status_col = "status", event_of_interest = "relapse",
                                     min_events = n_small_rel + 1))
  expect_equal(as.character(unique(g$variable)), "grp")
})
