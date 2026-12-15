# The backward (one-sweep) exact Hessian is the default of fast = TRUE fits that serve it: on unless
# options(nlmixr2est.outerHessianSweep = FALSE).  A fit it does not serve keeps the BFGS update (optimizer) and the
# exact-gradient covariance (covGrad), then the stencil, without a message.
nmTest({
  .swdOde <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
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
  .swdLin <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .swdFit <- function(mod, sweep = "unset", ..., msgs = FALSE) {
    .o <- if (identical(sweep, "unset")) {
      list(nlmixr2est.outerHessianSweep = NULL)
    } else {
      list(nlmixr2est.outerHessianSweep = sweep)
    }
    .m <- character(0)
    .f <- withr::with_options(.o, {
      withCallingHandlers(
        suppressWarnings(nlmixr(mod, nlmixr2data::theo_sd, "focei", foceiControl(print = 0, fast = TRUE, ...))),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    list(fit = .f, msg = .m)
  }
  .swdOk <- function() nlmixr2est:::.foceiSweepEngine()

  test_that("the sweep is the default: unset equals TRUE, FALSE keeps the BFGS update and covGrad", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.swdOk())
    .d <- .swdFit(.swdOde)
    .t <- .swdFit(.swdOde, TRUE)
    .f <- .swdFit(.swdOde, FALSE)
    expect_gt(.d$fit$env$optReturn$hessianEvaluations, 0L)
    expect_true(isTRUE(.d$fit$env$covRSweep))
    expect_identical(.d$fit$env$covRSource, "sweep")
    expect_equal(.d$fit$objective, .t$fit$objective, tolerance = 1e-8)
    expect_equal(.d$fit$env$optReturn$iterations, .t$fit$env$optReturn$iterations)
    expect_equal(sqrt(diag(.d$fit$cov)), sqrt(diag(.t$fit$cov)), tolerance = 1e-8)
    expect_identical(.f$fit$env$optReturn$hessianEvaluations, 0L)
    expect_null(.f$fit$env$covRSweep)
    expect_true(isTRUE(.f$fit$env$covRGrad))
    expect_equal(.d$fit$objective, .f$fit$objective, tolerance = 1e-4)
    expect_equal(sqrt(diag(.d$fit$cov)), sqrt(diag(.f$fit$cov)), tolerance = 1e-2)
  })

  test_that("a fit the sweep does not serve falls back to BFGS and covGrad without a message", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.swdOk())
    .d <- .swdFit(.swdLin)
    .f <- .swdFit(.swdLin, FALSE)
    expect_false(any(grepl("sweep", .d$msg)))
    # one refused call, then the BFGS update for the rest of the fit
    expect_lte(.d$fit$env$optReturn$hessianEvaluations, 1L)
    expect_false(isTRUE(.d$fit$env$covRSweep))
    expect_equal(.d$fit$objective, .f$fit$objective, tolerance = 1e-8)
    expect_equal(sqrt(diag(.d$fit$cov)), sqrt(diag(.f$fit$cov)), tolerance = 1e-8)
    # asked for explicitly, the decline is said
    .t <- .swdFit(.swdLin, TRUE)
    expect_true(any(grepl("sweep", .t$msg)))
  })

  test_that("outerTrustHessian = \"analytic\" is the exact Hessian: the sweep when it serves, else the forward one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.swdOk())
    .s <- .swdFit(.swdOde, outerTrustHessian = "analytic")
    .l <- .swdFit(.swdLin, outerTrustHessian = "analytic")
    expect_gt(.s$fit$env$optReturn$hessianEvaluations, 0L)
    expect_gt(.l$fit$env$optReturn$hessianEvaluations, 0L)
    expect_false(any(grepl("sweep", c(.s$msg, .l$msg))))
  })

  test_that("adjointGrad = TRUE keeps nlminb", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.swdOk())
    .a <- .swdFit(.swdOde, adjointGrad = TRUE)
    expect_identical(.a$fit$env$optReturn$hessianEvaluations, 0L)
    expect_match(paste(.a$fit$message, collapse = " "), "convergence")
    # the optimizer keeps nlminb; the covariance takes R from central differences of the exact gradient (no sweep
    # model: set-up plus covariance is shorter), unless the option asks for the sweep
    expect_false(isTRUE(.a$fit$env$covRSweep))
    expect_true(isTRUE(.a$fit$env$covRGrad))
    expect_equal(sum(.a$fit$env$covEvals[c("gill", "r", "s")]), 0L)
    .s <- .swdFit(.swdOde, TRUE, adjointGrad = TRUE)
    expect_true(isTRUE(.s$fit$env$covRSweep))
    expect_equal(sqrt(diag(.a$fit$cov)), sqrt(diag(.s$fit$cov)), tolerance = 1e-2)
  })
})
