test_that("coefficient moments retain coefficients and exact deletion support", {
  d <- read.csv(test_path("fixtures", "partial_deletion.csv"))
  for (method in c("none", "reg", "ipw", "dr")) {
    for (control in c("never", "not_yet")) {
      moments <- collapse_rcs(d, "y", "time", "g", "cluster", weights = "w",
        xformla = if (method == "none") NULL else ~x+z)
      full <- fit_csdid_moments(moments, control_group = control,
        est_method = method, inference = "jackknife", jackknife_method = "refit")
      point <- fit_csdid_moments_point(moments, control_group = control,
        est_method = method, inference = "jackknife",
        aggregation = c("simple", "group", "calendar", "dynamic"))
      expect_null(point$influence)
      expect_null(point$vcov)
      expect_equal(point$att_gt, full$att_gt, tolerance = 1e-12)
      expect_identical(point$att_map, full$att_map)
      expect_identical(point$att_support, full$att_support)
      expect_equal(point$aggregation, full$aggregation, tolerance = 1e-12)
      expect_equal(point$jackknife$att, full$jackknife$att, tolerance = 1e-12)
      expect_equal(point$jackknife$aggregate, full$jackknife$aggregate, tolerance = 1e-12)
      expect_identical(point$jackknife$aggregate_status, full$jackknife$aggregate_status)
      expect_identical(point$jackknife$support_changed, full$jackknife$support_changed)
      expect_identical(point$jackknife$att_reason, full$jackknife$att_reason)
      expect_equal(point$jackknife$aggregate_covariance, full$jackknife$aggregate_covariance,
        tolerance = 1e-12)
      expect_length(point$jackknife$aggregate[, "simple"], 13L)
      expect_true(all(is.finite(point$jackknife$aggregate[, "simple"])))
    }
  }
})

test_that("coefficient path skips the influence builder and defaults to one aggregate", {
  d <- make_test_data(unbalanced = TRUE)
  moments <- collapse_rcs(d, "y", "time", "cohort", "region")
  local_mocked_bindings(.build_influence_system = function(...) stop("must not build IF"))
  point <- fit_csdid_moments_point(moments)
  expect_named(point$aggregation$estimates, "simple")
  expect_true(is.finite(point$aggregation$estimates[[1L]]))
  expect_null(summary(point)$inference_comparison)
  expect_error(influence_function(point), "does not contain")
  expect_error(fit_csdid_moments_point(moments, jackknife_method = "linearized"), "exact refit")
})

test_that("fixed support and unidentified full samples remain failures", {
  d <- read.csv(test_path("fixtures", "partial_deletion.csv"))
  for (method in c("reg", "dr")) {
    moments <- collapse_rcs(d, "y", "time", "g", "cluster", weights = "w", xformla = ~x+z)
    point <- fit_csdid_moments_point(moments, est_method = method, inference = "jackknife",
      jackknife_support = "fixed")
    expect_false(is.finite(point$jackknife$aggregate["13", "simple"]))
    broken <- collapse_rcs(d[d$cluster != 13, ], "y", "time", "g", "cluster",
      weights = "w", xformla = ~x+z)
    expect_false(is.finite(fit_csdid_moments_point(broken, est_method = method)$aggregation$estimates["simple"]))
    d_rank <- d
    d_rank$z <- d_rank$x
    rank <- collapse_rcs(d_rank, "y", "time", "g", "cluster", weights = "w", xformla = ~x+z)
    expect_equal(fit_csdid_moments_point(rank, est_method = method)$att_gt,
      fit_csdid_moments(rank, est_method = method, inference = "none")$att_gt)
  }
})
