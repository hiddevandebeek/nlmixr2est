nmTest({
  # est = "laplace" with outerOpt = "trust" and the analytic (sweep) outer Hessian: the gradient comes from the sweep's
  # own solve (the sets' first-order rows, rxode2's pair mode hess = 4) and the Hessian reuses that solve and sweep.
  # Reference: the same fit with the adjoint gradient's own solve (NLMIXR2EST_NO_SWEEPGRAD).
  test_that("the Laplace gradient of the sweep solve is the adjoint gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function() {
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(
          fast = TRUE,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          sigdig = 8L,
          outerOpt = "trust",
          outerTrustHessian = "analytic",
          adjointGrad = TRUE,
          maxOuterIterations = 4L
        )
      )))
    }
    .sw <- .fit()
    skip_if(is.null(.sw$env$nLapInfoSweep), "the sweep Hessian did not run")
    expect_gt(.sw$env$nLapSweepGrad, 0L)
    withr::with_envvar(c(NLMIXR2EST_NO_SWEEPGRAD = "1"), {
      .ad <- .fit()
    })
    expect_null(.ad$env$nLapSweepGrad)
    expect_equal(.sw$objf, .ad$objf, tolerance = 1e-6)
    expect_equal(unname(.sw$theta), unname(.ad$theta), tolerance = 1e-5)
  })
})
