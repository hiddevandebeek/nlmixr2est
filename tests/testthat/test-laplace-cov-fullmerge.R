# A Laplace (generalized-likelihood) covariance step reads its theta-only R and S from the
# full stage (one step search and stencil), and the full covariance is the one the separate
# stages gave.
test_that("laplace covariance: one full stage, same covariance as the separate stages", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7; prop.sd <- 0.1
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .fit <- function() {
    suppressMessages(suppressWarnings(
      nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(fast = TRUE, print = 0L, calcTables = FALSE, rxControl = rxode2::rxControl(cores = 1L))
      )
    ))
  }
  .new <- .fit()
  withr::local_envvar(NLMIXR2EST_COV_NO_REUSE = "1")
  .old <- .fit()
  # merged: no theta-only step search, stencil or S legs
  expect_equal(unname(.new$env$covEvals[c("gill", "r", "s")]), c(0L, 0L, 0L))
  expect_true(all(.old$env$covEvals[c("gill", "r", "s")] > 0L))
  expect_true(.new$env$covEvals[["fullR"]] > 0L)
  expect_equal(.new$cov, .old$cov, tolerance = 1e-8)
  expect_equal(.new$parFixedDf$SE, .old$parFixedDf$SE, tolerance = 1e-8)
  expect_equal(.new$objf, .old$objf)
})
