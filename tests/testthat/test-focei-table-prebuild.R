# The table models of a fit that builds them on request (an adjoint Laplace fit) compile in the background beside
# the optimisation: the scope end leaves their builds pending, the tables join them, and the fit and its tables
# equal those of a fit without background compiles.
nmTest({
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
  .fit <- function(async) {
    .op <- options(rxode2.compile.async = async, rxode2.compile.jobs = NULL)
    on.exit(options(.op), add = TRUE)
    .ctl <- laplaceControl(adjointGrad = TRUE, print = 0L, covMethod = "", maxOuterIterations = 3L)
    suppressWarnings(suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, "laplace", .ctl)))
  }

  test_that("the table models build during the optimisation and the fit equals the one without", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .end <- get0(".rxCompileAsyncEnd", envir = asNamespace("rxode2"), inherits = FALSE)
    skip_if_not(is.function(.end) && "keep" %in% names(formals(.end)))
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .kept <- list()
    .orig <- .foceiCompileAsyncEnd
    testthat::local_mocked_bindings(
      .foceiCompileAsyncEnd = function(keep = character(0)) {
        .kept[[length(.kept) + 1L]] <<- keep
        .orig(keep)
      }
    )
    .f1 <- .fit(TRUE)
    expect_true(any(lengths(.kept) > 0L))
    expect_null(nlmixr2global$compileAsync)
    expect_null(nlmixr2global$tablePrebuild)
    .kept <- list()
    .f0 <- .fit(FALSE)
    expect_false(any(lengths(.kept) > 0L))
    expect_identical(.f1$objf, .f0$objf)
    expect_identical(.f1$theta, .f0$theta)
    expect_identical(as.data.frame(.f1), as.data.frame(.f0))
  })
})
