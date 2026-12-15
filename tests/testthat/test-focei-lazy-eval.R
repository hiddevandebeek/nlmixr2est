# The table / EBE model (predOnly) and the events FD model (predNoLhs) of a FOCEi bundle are built when asked for.
nmTest({
  test_that("predOnly and predNoLhs of a FOCEi fit are built on request", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    .m <- .fit$foceiModel
    .raw <- unclass(.m)
    expect_s3_class(.raw$inner, "rxode2")
    expect_null(.raw$predOnly)
    expect_null(.raw$predNoLhs)
    expect_true(isTRUE(.raw$eventsFdLazy))
    expect_gt(.raw$predNeq, 0L)
    .p <- .m$predOnly
    expect_s3_class(.p, "rxode2")
    expect_true("rx_pred_" %in% rxode2::rxLhs(.p))
    .f <- .m$predNoLhs
    expect_s3_class(.f, "rxode2")
    expect_identical(length(.f$state), .raw$predNeq)
    expect_identical(rxode2::rxDll(.m$predNoLhs), rxode2::rxDll(.f))
    # tables still work (they ask for predOnly)
    .fit2 <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(maxOuterIterations = 0L, print = 0L, covMethod = "")
    ))
    expect_true(all(c("PRED", "IPRED") %in% names(.fit2)))
    # a fit that reads the events FD model gets it built before the core starts
    .fit3 <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE, fallbackFD = TRUE)
    ))
    expect_s3_class(unclass(.fit3$foceiModel)$predNoLhs, "rxode2")
  })
})
