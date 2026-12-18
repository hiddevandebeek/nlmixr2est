nmTest({
  # adjointGrad = TRUE: every row of the decline table (.foceiAdjointTable) says what it declines, and the fit is then the
  # fit of the same call without adjointGrad (identical: the flag leaves no trace).  A case another change makes covered passes too: then its gradient must equal the forward one.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mk <- function(ini, model) {
    eval(parse(text = paste0("function() {\nini({\n", ini, "\n})\nmodel({\n", model, "\n})\n}")))
  }
  .ini <- "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7; prop.sd <- 0.1"
  .pars <- "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)"
  .ode <- "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)"
  .base <- .mk(.ini, paste(.pars, .ode, sep = "\n"))
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  .ctl <- function(adj, iter = 3L, ...) {
    .a <- list(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 3,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-8, rtol = 1e-8)
    )
    .dots <- list(...)
    .a[names(.dots)] <- .dots
    do.call(foceiControl, .a)
  }
  .fit <- function(mod, dat, adj, ...) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, ...))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  # `why`: the row's own text.  The adjoint fit says it once and equals the forward fit; a case that has become covered
  # (the route served it) must instead have the forward gradient
  .decline <- function(mod, dat, why, ...) {
    .a <- .fit(mod, dat, TRUE, ...)
    .f <- .fit(mod, dat, FALSE, ...)
    .served <- !is.null(.a$fit$env$nAdjSeeded) && .a$fit$env$nAdjSeeded > 0L
    if (.served) {
      # both gradients at ONE theta (the model's start, no outer iteration) with the modes of that theta: after 3 iterations
      # each fit stands at its own end point, with its own modes, and the two differ by more than the gradients do
      .a0 <- .fit(mod, dat, TRUE, iter = 0L, ...)
      .f0 <- .fit(mod, dat, FALSE, iter = 0L, ...)
      .g1 <- .foceiGradDirect(.a0$fit)
      .g0 <- .foceiGradDirect(.f0$fit)
      expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-5)
      # the objective at that same point (measured gradient agreement here 2e-7..3e-6: the forward event sensitivities at atol 1e-8 are the less exact); the 3-iteration end points are not compared (a small gradient difference moves nlminb path)
      expect_equal(.a0$fit$objf, .f0$fit$objf, tolerance = 1e-6)
    } else {
      expect_equal(sum(grepl(paste0("adjointGrad: ", why), .a$msg, fixed = TRUE)), 1L)
      # the flag leaves no trace: the same fit as the call without it
      expect_identical(.a$fit$objf, .f$fit$objf)
      expect_identical(.a$fit$theta, .f$fit$theta)
      expect_identical(.a$fit$env$nAnalyticGrad, .f$fit$env$nAnalyticGrad)
      expect_identical(.a$fit$control$etaPolish, .f$fit$control$etaPolish)
      expect_identical(.a$fit$control$outerOptTxt, .f$fit$control$outerOptTxt)
    }
    expect_false(any(grepl("adjointGrad", .f$msg)))
    invisible(.served)
  }

  test_that("fast = FALSE, outerTrustHessian = 'analytic', nAGQ and detHessian = 'conditional' are declined and named", {
    .skipDisc()
    .d <- .theo()
    .decline(.base, .d, "the adjoint gradient needs fast = TRUE", fast = FALSE)
    .decline(
      .base,
      .d,
      "outerTrustHessian = \"analytic\" without the sweep Hessian is not covered",
      outerTrustHessian = "analytic"
    )
    .decline(.base, .d, "AGQ or Laplace (nAGQ > 0) is not covered", nAGQ = 3L)
    .decline(.base, .d, "detHessian = \"conditional\" is not covered", detHessian = "conditional")
  })
  test_that("trust with outerTrustHessian = 'analytic' is not declined when the sweep Hessian serves the fit", {
    .skipDisc()
    .d <- .theo()
    .a <- .fit(.base, .d, TRUE, outerOpt = "trust", outerTrustHessian = "analytic")
    .f <- .fit(.base, .d, FALSE, outerOpt = "trust", outerTrustHessian = "analytic")
    # no decline is said: the sweep's own forward solve serves the gradient (so nAdjSeeded stays 0), and the fit is the forward fit
    expect_false(any(grepl("adjointGrad", .a$msg)))
    expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-6)
    expect_equal(.a$fit$theta, .f$fit$theta, tolerance = 1e-4)
    # one derivative stack: the sweep model's. The adjoint solve is never entered and its companion is never built
    expect_identical(.a$fit$env$nAdjSolve, 0L)
    expect_identical(.a$fit$env$nAdjSeeded, 0L)
    expect_gt(.a$fit$env$nShareGrad, 0L)
  })
  test_that("trust FOCE with the sweep Hessian runs on the sweep model's solve alone", {
    .skipDisc()
    .a <- .fit(.base, .theo(), TRUE, outerOpt = "trust", outerTrustHessian = "analytic", interaction = FALSE)
    .f <- .fit(.base, .theo(), FALSE, outerOpt = "trust", outerTrustHessian = "analytic", interaction = FALSE)
    expect_false(any(grepl("adjointGrad", .a$msg)))
    expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-4)
    expect_identical(.a$fit$env$nAdjSolve, 0L)
    expect_identical(.a$fit$env$nAdjSeeded, 0L)
  })
  test_that("a linCmt() model is served by the adjoint, its gradient equal to the forward one", {
    .skipDisc()
    .lin <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7",
      "cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka); cp <- linCmt(); cp ~ add(add.sd)"
    )
    .dl <- .theo()
    .dl$CMT <- ifelse(.dl$CMT == 1, "depot", "central")
    .rx <- rxode2::rxControl(method = "dop853", atol = 1e-11, rtol = 1e-11)
    .a <- .fit(.lin, .dl, TRUE, iter = 0L, rxControl = .rx, sigdig = 8)
    .f <- .fit(.lin, .dl, FALSE, iter = 0L, rxControl = .rx, sigdig = 8)
    # the adjoint served the fit (the linear compartments are solved as ODEs for it), no silent fallback
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    expect_equal(.foceiGradDirect(.a$fit), .foceiGradDirect(.f$fit), tolerance = 1e-8)
    expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-8)
  })
  test_that("an estimated boxCox lambda and a model with ll() are declined and named", {
    .skipDisc()
    .d <- .theo()
    .lam <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7; lambda <- c(-2, 0.3, 2)",
      paste(
        .pars,
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v; cp ~ add(add.sd) + boxCox(lambda)",
        sep = "\n"
      )
    )
    .decline(.lam, .d, "an estimated boxCox/yeoJohnson lambda is not covered")
    .ll <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7",
      paste(
        "ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v",
        "ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2",
        sep = "\n"
      )
    )
    .decline(.ll, .d, "an ll() endpoint (the exact Laplace) is not covered")
  })

  test_that("replace, multiply, EVID = 2 and MDV = 1 records are declined and named", {
    .skipDisc()
    .d <- .theo()
    .dd <- .d[.d$EVID == 0 & .d$ID <= 3, ][c(1, 5, 9), ]
    .dd$EVID <- 2L
    .dd$DV <- NA_real_
    .dd$TIME <- .dd$TIME + 0.01
    .e2 <- rbind(.d, .dd)
    .e2 <- .e2[order(.e2$ID, .e2$TIME, -.e2$EVID), ]
    .decline(.base, .e2, "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered")
    .mdv <- .d
    .mdv$MDV <- 0L
    .mdv$MDV[.mdv$EVID == 1] <- 1L
    .mdv$MDV[.mdv$EVID == 0 & .mdv$TIME > 20 & .mdv$ID < 4] <- 1L
    .decline(.base, .mdv, "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered")
  })

  test_that("EVID = 7, replace, multiply and compartment-off records are served: the adjoint matches the forward", {
    .skipDisc()
    .d <- .theo()
    .ev <- function(evid, amt, cmt) {
      .r <- .d[.d$EVID == 0 & .d$TIME > 5 & .d$TIME < 6, ][1:3, ]
      .r$EVID <- evid
      .r$AMT <- amt
      .r$CMT <- cmt
      .r$DV <- NA_real_
      .r$TIME <- .r$TIME + 0.01
      .e <- rbind(.d, .r)
      .e[order(.e$ID, .e$TIME, -.e$EVID), ]
    }
    .why <- "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
    # (.decline() compares the objective and the gradient of the adjoint fit with the forward's when it is served)
    for (.e in list(.ev(5, 10, 2), .ev(6, 0.5, 2), .ev(2, 0, -2), .ev(5, 10, 1), .ev(6, 0.5, 1), .ev(7, 5, 1))) {
      .decline(.base, .e, .why)
      expect_gt(.fit(.base, .e, TRUE)$fit$env$nAdjSeeded, 0L)
    }
  })

  test_that("time in a statement that reads no state and a dosing modifier reading time are declined and named", {
    .skipDisc()
    .pk <- .mk(
      .ini,
      paste(
        "ka <- exp(tka); cl <- exp(tcl + eta.cl) * (1 + 0.01 * t); v <- exp(tv + eta.v)",
        .ode,
        sep = "\n"
      )
    )
    .decline(.pk, .theo(), "time in a statement that reads no state is not covered")
    .td <- .mk(
      paste(.ini, "tf <- 0.4", sep = "; "),
      paste(
        "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); f(depot) <- exp(tf) * (1 + 0.02 * t)",
        .ode,
        sep = "\n"
      )
    )
    .d <- .theo()
    .dd <- .d[.d$EVID == 1, ]
    .dd$TIME <- 12
    .d <- rbind(.d, .dd)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .decline(.td, .d, "a dosing modifier reading time or a time-varying covariate is not covered")
  })

  test_that("delay() and mtime() are named by what they are, not by a symbolic failure", {
    .skipDisc()
    .del <- .mk(
      .ini,
      paste(
        .pars,
        "d/dt(depot) <- -ka * depot; d/dt(center) <- delay(depot, 0.5) * ka - cl / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .decline(.del, .theo(), "delay() is not covered")
    .mt <- .mk(
      paste(.ini, "tmt <- log(10)", sep = "; "),
      paste(
        .pars,
        "mtime(t1) <- exp(tmt)",
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl * (1 + (t > t1)) / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .decline(.mt, .theo(), "mtime() (a model-defined event time) is not covered")
  })

  test_that("an internal error of the adjoint build is a warning that says 'internal error', not a silent decline", {
    expect_warning(
      .m <- .foceiAdjointInternalError(simpleError("variable names are limited to 10000 bytes")),
      "adjointGrad: internal error: variable names are limited to 10000 bytes",
      fixed = TRUE
    )
    expect_identical(.m, "internal error: variable names are limited to 10000 bytes")
  })
  test_that("an error while the adjoint expansion is built warns 'internal error' and the fit runs forward", {
    .skipDisc()
    # (the augmented models are cached by their key, which a mock does not change)
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    testthat::local_mocked_bindings(
      .foceiAdjointBody = function(...) stop("boom of the build"),
      .package = "nlmixr2est"
    )
    # (a model of its own: the outer model of the others is already built)
    .own <- .mk(
      .ini,
      paste(sub("exp(tcl + eta.cl)", "1.01 * exp(tcl + eta.cl)", .pars, fixed = TRUE), .ode, sep = "\n")
    )
    .f <- suppressMessages(nlmixr2(.own, .theo(), "focei", .ctl(TRUE)))
    # (nlmixr2 collects the warnings of a fit in its runInfo)
    expect_true(any(grepl("adjointGrad: internal error: boom of the build", .f$runInfo, fixed = TRUE)))
  })
  test_that("an error while the adjoint companion is built is an 'internal error' warning, a planned decline keeps its text", {
    .skipDisc()
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    rm(list = ls(.foceiHessianSweepCompCache, all.names = TRUE), envir = .foceiHessianSweepCompCache)
    testthat::local_mocked_bindings(
      .foceiAdjointInternalError = function(e) {
        warning("seen: ", conditionMessage(e), call. = FALSE)
        paste0("internal error: ", conditionMessage(e))
      },
      .package = "nlmixr2est"
    )
    .a <- .foceiAdjointWhy
    .a$err <- NULL
    # the join of the model's build fails: the condition is carried to the set-up, which warns with its text
    .a$err <- simpleError("gcc said no")
    expect_warning(.r <- .foceiAdjointBuildFailed(), "seen: gcc said no", fixed = TRUE)
    expect_null(.r)
    expect_identical(.a$build, "internal error: gcc said no")
    # without a condition it is the planned text
    .a$err <- NULL
    expect_null(.foceiAdjointBuildFailed())
    expect_identical(.a$build, "the adjoint companion did not build")
  })
})
