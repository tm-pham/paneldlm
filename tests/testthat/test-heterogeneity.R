test_that("omnibus Wald statistic matches a direct computation", {
  fit <- fit_small(by = "region")
  ht <- test_heterogeneity(fit)
  w <- colSums(fit$exposure$block$B)
  nm <- fit$exposure$terms$coef_names
  theta <- vapply(nm, function(n) sum(w * coef(fit)[n]), numeric(1))
  L <- rbind(c(-w, w, 0 * w), c(-w, 0 * w, w))
  V <- vcov(fit)
  d <- theta[-1] - theta[1]
  chi2 <- as.numeric(t(d) %*% solve(L %*% V %*% t(L), d))
  expect_equal(ht$chi2_stat, chi2)
  expect_equal(ht$df, 2)
  expect_equal(attr(ht, "groups")$cum_log_rr, unname(theta))
  expect_equal(attr(ht, "groups")$cum_log_rr,
               cumulative_effect(fit)$beta)
})

test_that("the reference group can be chosen by label", {
  fit <- fit_small(by = "region")
  a <- test_heterogeneity(fit, reference = 1)
  b <- test_heterogeneity(fit, reference = "region_C")
  expect_equal(a$chi2_stat, b$chi2_stat) # Wald test is invariant to reference
  expect_equal(b$reference_group, "region_C")
})

test_that("a fit without groups is rejected", {
  expect_error(test_heterogeneity(fit_small()), "single exposure term")
})
