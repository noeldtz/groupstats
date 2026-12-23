# Synthetic long-format data: 12 subjects x 3 time points x 2 populations
make_data <- function() {
  set.seed(1)
  d <- expand.grid(subject = paste0("s", 1:12), timepoint = c("t0", "t1", "t2"),
                   population = c("popA", "popB"), stringsAsFactors = FALSE)
  d$group <- ifelse(as.integer(sub("s", "", d$subject)) <= 6, "ctrl", "case")
  d$value <- rnorm(nrow(d), 10, 2) + (d$group == "case") * 2 + (d$timepoint == "t2") * 1.5
  d$count <- rpois(nrow(d), 20)
  d$status <- ifelse(d$value > 11, "pos", "neg")
  d
}

test_that("calc_ttest matches stats::t.test (Welch, unpaired)", {
  d <- make_data()
  sub <- d[d$population == "popA" & d$timepoint == "t0", ]
  res <- suppressWarnings(calc_ttest(sub, x_col = "group", y_col = "value"))
  ref <- t.test(value ~ group, data = sub)
  expect_equal(res$p, ref$p.value, tolerance = 1e-8)
  expect_equal(res$.y., "value")
})

test_that("paired tests match subjects by id_col, not by row order", {
  d <- make_data()
  sub <- d[d$population == "popA" & d$timepoint %in% c("t0", "t1"), ]
  shuffled <- sub[sample(nrow(sub)), ]
  res <- suppressWarnings(calc_ttest(shuffled, x_col = "timepoint", y_col = "value",
                                     paired = TRUE, id_col = "subject"))
  a <- sub[sub$timepoint == "t0", ]; b <- sub[sub$timepoint == "t1", ]
  b <- b[match(a$subject, b$subject), ]
  expect_equal(res$p, t.test(a$value, b$value, paired = TRUE)$p.value, tolerance = 1e-8)
  expect_error(calc_ttest(sub, x_col = "timepoint", y_col = "value", paired = TRUE), "id_col")
})

test_that("paired tests drop incomplete subjects with a warning", {
  d <- make_data()
  sub <- d[d$population == "popA" & d$timepoint %in% c("t0", "t1"), ]
  sub <- sub[!(sub$subject == "s1" & sub$timepoint == "t1"), ]
  expect_warning(
    res <- uni_wilcox(sub, var_col = "population", val_col = "value", group_col = "timepoint",
                      paired = TRUE, id_col = "subject"),
    "excluded")
  expect_equal(res$n_pairs, 11)
})

test_that("uni_wilcox matches stats::wilcox.test and orders groups by group_levels", {
  d <- make_data()
  sub <- d[d$timepoint == "t0", ]
  res <- suppressMessages(uni_wilcox(sub, var_col = "population", val_col = "value",
                                     group_col = "group", group_levels = c("ctrl", "case")))
  expect_equal(nrow(res), 2)
  expect_true(all(res$group1 == "ctrl" & res$group2 == "case"))
  a <- sub[sub$population == "popA", ]
  ref <- wilcox.test(a$value[a$group == "ctrl"], a$value[a$group == "case"], exact = FALSE)
  expect_equal(res[res$variable == "popA", "p-value"], ref$p.value, tolerance = 1e-8)
  expect_equal(res$p_adjusted_fdr, p.adjust(res$`p-value`, "fdr"))
})

test_that("uni_binary_cat matches stats::fisher.test", {
  d <- make_data()
  sub <- d[d$timepoint == "t0" & d$population == "popA", ]
  res <- suppressMessages(uni_binary_cat(sub, var_col = "population", val_col = "status",
                                         group_col = "group", group_levels = c("ctrl", "case")))
  expect_equal(res$`p-value`, fisher.test(table(sub$status, sub$group))$p.value, tolerance = 1e-8)
})

test_that("uni_binary_cat one_vs_rest compares each category with all others", {
  d <- data.frame(variable = "subtype", value = rep(c("A", "B", "C"), c(20, 15, 10)),
                  response = rep(c("NR", "CR", "NR", "CR", "NR"), c(5, 15, 9, 6, 10)))
  res <- suppressMessages(uni_binary_cat(d, var_col = "variable", val_col = "value", group_col = "response",
                                         group_levels = c("NR", "CR"), baseline_group = "one_vs_rest"))
  expect_setequal(res$category, c("A", "B", "C"))
  expect_true(all(res$baseline_group == "All Other Groups"))
  for (cat in res$category) {
    ref <- fisher.test(table(d$value != cat, d$response != "CR"))   # odds of CR, category vs rest
    row <- res[res$category == cat, ]
    expect_equal(row$`p-value`, ref$p.value)
    expect_equal(row$`odds ratio (exp(coef))`, unname(ref$estimate))
    expect_equal(c(row$ci_lower, row$ci_upper), as.numeric(ref$conf.int))
  }
  expect_gt(res$`odds ratio (exp(coef))`[res$category == "A"], 1)
  expect_equal(res$`odds ratio (exp(coef))`[res$category == "C"], 0)   # no responders in C
  expect_equal(res$p_adjusted_fdr, p.adjust(res$`p-value`, "fdr"))
  # the default is still one overall test per variable
  overall <- suppressMessages(uni_binary_cat(d, var_col = "variable", val_col = "value",
                                             group_col = "response", group_levels = c("NR", "CR")))
  expect_equal(nrow(overall), 1)
  expect_equal(overall$`p-value`, fisher.test(table(d$value, d$response))$p.value)
})

test_that("adjust_p_values corrects over all rows or within groups", {
  x <- data.frame(g = c("a", "a", "b", "b"), p = c(0.01, 0.04, 0.02, 0.03))
  expect_equal(adjust_p_values(x, "holm", "all")$p.adj, p.adjust(x$p, "holm"))
  by_group <- adjust_p_values(x, "holm", "group", grouping_cols = "g")
  expect_equal(by_group$p.adj, c(p.adjust(x$p[1:2], "holm"), p.adjust(x$p[3:4], "holm")))
})

test_that("calc_anova, calc_kruskal and calc_friedman return their omnibus tests", {
  d <- make_data()
  sub <- d[d$population == "popA", ]
  an <- suppressWarnings(calc_anova(sub, x_col = "timepoint", y_col = "value"))
  expect_equal(unique(an$anova_p), oneway.test(value ~ timepoint, sub, var.equal = TRUE)$p.value,
               tolerance = 1e-8)
  kw <- calc_kruskal(sub, x_col = "timepoint", y_col = "value")
  expect_equal(unique(kw$kw_p), kruskal.test(value ~ factor(timepoint), sub)$p.value, tolerance = 1e-8)
  fr <- calc_friedman(sub, x_col = "timepoint", y_col = "value", id_col = "subject")
  expect_equal(nrow(fr), 3)
  expect_equal(unique(fr$n_subjects), 12)
})

test_that("column names with spaces work", {
  d <- make_data()
  names(d)[names(d) == "group"] <- "ALL status before LD"
  res <- suppressWarnings(calc_ttest(d, x_col = "ALL status before LD", y_col = "value",
                                     grouping_cols = c("population", "timepoint")))
  expect_equal(nrow(res), 6)
})

test_that("trend, McNemar and chi-square tests run", {
  d <- make_data()
  sub <- d[d$population == "popA", ]
  jt <- calc_jonckheere(sub, x_col = "timepoint", y_col = "value", x_order = c("t0", "t1", "t2"))
  expect_equal(jt$levels, "t0 < t1 < t2")
  pt <- calc_prop_trend(sub, x_col = "timepoint", y_col = "status", event = "pos",
                        x_order = c("t0", "t1", "t2"))
  expect_true(is.finite(pt$p))
  mc <- calc_mcnemar(sub, x_col = "timepoint", y_col = "status", id_col = "subject",
                     x_order = c("t0", "t2"))
  expect_equal(mc$n_pairs, 12)
  cs <- suppressWarnings(calc_chisq(sub, x_col = "group", y_col = "status", grouping_cols = "timepoint"))
  expect_equal(nrow(cs), 3)
})

test_that("mixed models fit per group", {
  d <- make_data()
  lmm <- suppressWarnings(calc_lmm(d, x_col = "timepoint", y_col = "value", id_col = "subject",
                                   grouping_cols = "population", baseline = "t0"))
  expect_equal(nrow(lmm), 4)
  expect_true(all(lmm$group1 == "t0"))
  glmm <- suppressWarnings(calc_glmm(d, x_col = "timepoint", y_col = "count", id_col = "subject",
                                     grouping_cols = "population", family = poisson()))
  expect_equal(nrow(glmm), 6)
})

test_that("correlations", {
  d <- make_data()
  w <- data.frame(a = d$value[1:36], b = d$value[37:72], c = d$count[1:36])
  cm <- calc_cor_matrix(w)
  expect_equal(nrow(cm), 6)   # 3 pairs, both orders
  ref <- suppressWarnings(cor.test(w$a, w$b, method = "spearman", exact = FALSE))
  expect_equal(cm$p[cm$var1 == "a" & cm$var2 == "b"], ref$p.value)
  cc <- calc_correlation(w, x_col = "a", y_col = "b")
  expect_equal(nrow(cc), 1)
})

test_that("calc_fisher gives the exact test, per group, and stops on a single level", {
  d <- data.frame(cluster = rep(c("1", "2", "3"), each = 10),
                  sample_type = rep(c("PB", "BM", "BM", "PB", "BM"), 6),
                  set = rep(c("a", "b"), 15))
  res <- calc_fisher(d, x_col = "cluster", y_col = "sample_type")
  expect_equal(res$p, stats::fisher.test(table(d$cluster, d$sample_type))$p.value)
  expect_equal(res$test, "Fisher's exact")
  expect_true(is.na(res$odds_ratio))
  two <- calc_fisher(d[d$cluster != "3", ], x_col = "cluster", y_col = "sample_type")
  expect_true(is.finite(two$odds_ratio) && two$conf.low < two$conf.high)
  per_set <- calc_fisher(d, x_col = "cluster", y_col = "sample_type", grouping_cols = "set", p.adj.scope = "all")
  expect_equal(nrow(per_set), 2)
  expect_equal(per_set$p.adj, p.adjust(per_set$p, "fdr"))
  expect_error(calc_fisher(d[d$cluster == "1", ], x_col = "cluster", y_col = "sample_type"), "at least 2 levels")
  expect_error(calc_fisher(d, x_col = "cluster", y_col = "nope"), "no column")
})

test_that("calc_fisher simulates with a fixed seed when the exact test does not fit, and keeps the session's random state", {
  set.seed(42); before <- runif(1); set.seed(42)
  d <- data.frame(x = rep(LETTERS[1:6], each = 40), y = rep(letters[1:6], 40))
  r1 <- calc_fisher(d, x_col = "x", y_col = "y", workspace = 2e5, B = 2000)
  expect_equal(runif(1), before)   # the session's random numbers are unchanged
  r2 <- calc_fisher(d, x_col = "x", y_col = "y", workspace = 2e5, B = 2000)
  expect_equal(r1$test, "Fisher's exact (Monte Carlo p)")
  expect_equal(r1$p, r2$p)
})

test_that("adjust_p_values corrects within groups, on any p column, and keeps the class", {
  res <- data.frame(day = rep(c(0, 7), each = 3), pv = c(0.01, 0.02, 0.5, 0.03, NA, 0.9))
  out <- adjust_p_values(res, "fdr", "group", "day", p_col = "pv", adj_col = "fdr")
  expect_s3_class(out, "data.frame")
  expect_equal(out$fdr[1:3], p.adjust(res$pv[1:3], "fdr"))
  expect_equal(out$fdr[4:6], p.adjust(res$pv[4:6], "fdr"))
  dt <- adjust_p_values(data.table::as.data.table(res), "fdr", p_col = "pv", adj_col = "fdr")
  expect_s3_class(dt, "data.table")
  expect_equal(dt$fdr, p.adjust(res$pv, "fdr"))
  expect_error(adjust_p_values(res, "fdr", p_col = "nope"), "not found")
})

test_that("uni_wilcox corrects within each value of p.adj.by, also the odds-ratio p-values", {
  d <- make_data()
  res <- suppressMessages(suppressWarnings(uni_wilcox(d, var_col = c("population", "timepoint"), val_col = "value",
                                                      group_col = "group", p.adj.by = "timepoint")))
  for (tp in unique(res$timepoint)) {
    r <- res[res$timepoint == tp, ]
    expect_equal(r$p_adjusted_fdr, p.adjust(r[["p-value"]], "fdr"))
    expect_equal(r[["p_adjusted_fdr (odds ratio)"]], p.adjust(r[["p-value (odds ratio)"]], "fdr"))
  }
  expect_error(uni_wilcox(d, var_col = "population", val_col = "value", group_col = "group",
                          p.adj.by = "timepoint"), "var_col")
})

test_that("calc_correlation keeps untested groups and returns the unrounded coefficient", {
  set.seed(2)
  d <- data.frame(pop = rep(c("A", "B"), c(10, 3)), x = rnorm(13), y = rnorm(13))
  res <- calc_correlation(d, x_col = "x", y_col = "y", grouping_cols = "pop", min_obs = 4)
  expect_equal(res$n, c(10, 3))
  a <- d[d$pop == "A", ]
  expect_equal(res$cor[1], cor(a$x, a$y, method = "spearman"))
  expect_true(is.na(res$cor[2]) && is.na(res$p[2]))
  expect_equal(res$p.adj[1], res$p[1])   # one tested group: nothing to correct
  pear <- calc_correlation(a, x_col = "x", y_col = "y", method = "pearson")
  expect_equal(pear$cor, cor(a$x, a$y))
  expect_true(pear$conf.low < pear$cor && pear$cor < pear$conf.high)
  expect_error(calc_correlation(d, x_col = "x", y_col = "y", min_obs = 2), "at least 3")
})

test_that("uni_binary_cat stops instead of skipping a variable when its test fails", {
  d <- data.frame(id = 1:20, variable = "v", value = rep(c("a", "b"), 10), group = rep(c("g1", "g2"), each = 10))
  res <- suppressMessages(uni_binary_cat(d, var_col = "variable", val_col = "value", group_col = "group"))
  expect_equal(res$test, "Fisher's exact")
})
