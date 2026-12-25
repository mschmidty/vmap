test_that("summarize_trajectory_series computes causal drops, recovery, and OLS slopes accurately", {
  # 4 synthetic 10-year pixel/plot trajectories (columns = t-9 .. t):
  # 1) Undisturbed mature forest (flat 0.60)
  # 2) Severe fire at t-3 (trough = col 7 = 0.10) with post-fire recovery to 0.38
  # 3) Monotonic greening (+0.05/yr, no disturbance drop)
  # 4) All-NA masked pixel
  nbr <- rbind(
    rep(0.60, 10),
    c(0.60, 0.60, 0.58, 0.59, 0.62, 0.60, 0.10, 0.18, 0.28, 0.38),
    seq(0.10, 0.55, by = 0.05),
    rep(NA_real_, 10)
  )
  # Introduce one NA cloud year in row 2 (col 2) to verify NA resilience
  nbr[2, 2] <- NA_real_

  ndvi <- rbind(
    rep(0.75, 10),
    c(0.75, 0.74, 0.73, 0.74, 0.76, 0.72, 0.22, 0.30, 0.40, 0.48),
    seq(0.20, 0.65, by = 0.05),
    rep(NA_real_, 10)
  )
  ndmi <- rbind(
    rep(0.30, 10),
    c(0.30, 0.30, 0.28, 0.25, 0.20, 0.10, -0.10, -0.08, -0.04, 0.02),
    seq(0.00, 0.45, by = 0.05),
    rep(NA_real_, 10)
  )

  out <- summarize_trajectory_series(nbr, ndvi, ndmi)
  expect_equal(names(out), trajectory_feature_names())
  expect_equal(nrow(out), 4L)

  # Row 1: flat undisturbed
  expect_equal(out$ls_traj_nbr_drop10[[1]], 0.0, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_recovery[[1]], 0.0, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_slope5[[1]], 0.0, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_slope10[[1]], 0.0, tolerance = 1e-6)

  # Row 2: severe disturbance at t-3 followed by recovery
  expect_equal(out$ls_traj_nbr_min10[[2]], 0.10, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_max10[[2]], 0.62, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_drop10[[2]], 0.52, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_recovery[[2]], 0.28, tolerance = 1e-6)
  expect_equal(out$ls_traj_yrs_since_min_nbr[[2]], 3.0)
  expect_equal(out$ls_traj_ndvi_drop10[[2]], 0.54, tolerance = 1e-6)

  # Row 3: monotonic greening (+0.05/yr, zero causal drop)
  expect_equal(out$ls_traj_nbr_drop10[[3]], 0.0, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_recovery[[3]], 0.45, tolerance = 1e-6)
  expect_equal(out$ls_traj_yrs_since_min_nbr[[3]], 9.0)
  expect_equal(out$ls_traj_nbr_slope5[[3]], 0.05, tolerance = 1e-6)
  expect_equal(out$ls_traj_nbr_slope10[[3]], 0.05, tolerance = 1e-6)
  expect_equal(out$ls_traj_ndmi_slope5[[3]], 0.05, tolerance = 1e-6)

  # Row 4: all-NA row returns clean NA_real_ (never NaN/Inf)
  expect_true(all(is.na(unlist(out[4, ]))))
})
