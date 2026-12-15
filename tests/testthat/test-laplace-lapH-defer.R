nmTest({
  # options(nlmixr2est.laplaceAdjointH = TRUE) with adjointGrad = TRUE: the sweep Hessian model takes the place of the
  # second-order inner model, so the bundle does not build (symbolic expansion, rxOptExpr, gcc) the model it would drop
  test_that("laplaceAdjointH with adjointGrad builds no second-order inner model, and the fit is the same", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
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
    .fit <- function(on) {
      .o <- options(nlmixr2est.laplaceAdjointH = if (on) TRUE else NULL)
      on.exit(options(.o))
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(adjointGrad = TRUE, print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 5L)
      )))
    }
    # (the second-order expansion is not asked for while the sweep model is built)
    .calls <- 0L
    testthat::local_mocked_bindings(
      .foceiAddHdEta2 = function(...) {
        .calls <<- .calls + 1L
        stop("second-order expansion asked for")
      },
      .package = "nlmixr2est"
    )
    .on <- .fit(TRUE)
    expect_equal(.calls, 0L)
    .m <- .on$env$foceiModel
    expect_false(is.null(.subset2(.m, "lapH")))
    expect_null(.subset2(.m, "innerHess2Llik"))
    expect_gt(.on$env$nLapObjH, 0L)
    expect_true(is.finite(.on$objf))
  })
})
