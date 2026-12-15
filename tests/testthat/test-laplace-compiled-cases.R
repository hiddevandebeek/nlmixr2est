nmTest({
  # The Laplace adjoint gradient (the compiled Jacobian companion) against the forward gradient, at solver tolerance
  # 1e-10: one case per construct.  The adjoint must run (no subject refused or sent to the finite difference), and
  # the sweep Hessian must be the finite difference of the gradient.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mod <- function(
    err = "cp ~ add(add.sd)",
    extra = "",
    sd = "add.sd <- 0.7",
    cl = "exp(tcl + eta.cl)",
    ic = "",
    ka = "exp(tka)",
    ode = "",
    cp = "center / v"
  ) {
    eval(parse(
      text = sprintf(
        "function() {
           ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %s eta.cl ~ 0.3; eta.v ~ 0.1; %s })
           model({ ka <- %s; cl <- %s; v <- exp(tv + eta.v)
             d/dt(depot) <- -ka * depot%s; d/dt(center) <- ka * depot - cl / v * center
             %s
             cp <- %s; %s })
         }",
        extra,
        sd,
        ka,
        cl,
        ode,
        ic,
        cp,
        err
      )
    ))
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  # one fit per route; the gradient at a point away from the estimates, the messages of the fit
  .both <- function(mod, dat, cores = 1L) {
    .one <- function(on) {
      .acc <- new.env()
      .acc$msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          mod,
          dat,
          "laplace",
          laplaceControl(
            print = 0L,
            covMethod = "",
            calcTables = FALSE,
            fast = TRUE,
            adjointGrad = on,
            etaPolish = "none",
            sigdig = 8,
            maxOuterIterations = 0L,
            maxInnerIterations = 300L,
            rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores)
          )
        )),
        message = function(m) {
          .acc$msg <- c(.acc$msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      .th <- .f$theta * 1.02
      .om <- .f$omega * 1.1
      .g <- tryCatch(nlmixr2ObjGrad(.f, theta = .th, omega = .om), error = function(e) NULL)
      list(g = .g, f = .f, s = .f$env$.foceiGradPooledSetup, msg = .acc$msg)
    }
    .r <- list(adj = .one(TRUE), fwd = .one(FALSE))
    if (is.null(.r$fwd$g)) {
      # (no forward gradient for this fit, a censored one: the central difference of the objective, steps 1e-3 and
      # 2e-3 of each theta, extrapolated)
      .f <- .r$adj$f
      .th <- .f$theta * 1.02
      .om <- .f$omega * 1.1
      .o <- function(.t) nlmixr2ObjGrad(.f, theta = .t, omega = .om)$objective
      .d <- function(.i, .h) {
        .e <- replace(numeric(length(.th)), .i, .h * .th[.i])
        (.o(.th + .e) - .o(.th - .e)) / (2 * .h * .th[.i])
      }
      .gr <- vapply(seq_along(.th), function(.i) (4 * .d(.i, 1e-3) - .d(.i, 2e-3)) / 3, 1)
      names(.gr) <- names(.th)
      .r$fwd$g <- structure(list(objective = .o(.th), gradient = .gr), nAdjSeeded = 0L, fd = TRUE)
    }
    .r
  }
  # The limit: the adjoint and the forward gradient integrate different systems at solver tolerance 1e-10, so they
  # differ by solver noise (a moving covariate: 1.0e-7 at 1e-10).
  .expectSame <- function(r, tolerance = 1e-6) {
    expect_false(is.null(r$adj$s$adjTrans))
    expect_gt(attr(r$adj$g, "nAdjSeeded"), 0L)
    expect_equal(attr(r$fwd$g, "nAdjSeeded"), 0L)
    .fd <- isTRUE(attr(r$fwd$g, "fd"))
    if (.fd) {
      tolerance <- max(tolerance, 1e-4)
    }
    expect_length(grep("adjointGrad:", r$adj$msg, fixed = TRUE, value = TRUE), 0L)
    expect_equal(r$adj$g$objective, r$fwd$g$objective, tolerance = 1e-6)
    .b <- r$fwd$g$gradient
    .a <- r$adj$g$gradient[names(.b)]
    expect_true(all(is.finite(.a)))
    expect_lt(max(abs(.a - .b)) / max(abs(.b)), tolerance)
  }

  test_that("censored observations (M3, M4) and a limit (M2): the compiled adjoint gives the forward gradient", {
    .skipAdj()
    .d <- .theo()
    .lo <- .d$EVID == 0 & .d$DV < 1.5
    .d$CENS <- 0L
    .d$CENS[.lo] <- 1L
    .d$DV[.lo] <- 1.5
    .expectSame(.both(.mod(), .d))
    .d$LIMIT <- 0
    .expectSame(.both(.mod(), .d))
    .d2 <- .theo()
    .d2$LIMIT <- ifelse(.d2$EVID == 0, 0.5, NA_real_)
    .expectSame(.both(.mod(), .d2))
  })

  test_that("a sweep without weights (the inner Hessian recomputed) gives the forward gradient", {
    .skipAdj()
    withr::local_envvar(NLMIXR2EST_LAP_H_RECALC = "1")
    .d <- .theo()
    .d$CENS <- 0L
    .d$CENS[.d$EVID == 0 & .d$DV < 1.5] <- 1L
    .d$DV[.d$CENS == 1L] <- 1.5
    .expectSame(.both(.mod(), .d))
  })

  test_that("a covariate that changes within a subject, a steady-state bolus and infusion, a modeled duration", {
    .skipAdj()
    .d <- .theo()
    .d$TV <- .d$WT * (1 + 0.03 * .d$TIME)
    .expectSame(.both(.mod(extra = "wcl <- 0.5;", cl = "exp(tcl + eta.cl + wcl * log(TV / 70))"), .d))
    .s <- .theo()
    .s$SS <- 0L
    .s$II <- 0
    .s$SS[.s$EVID == 1] <- 1L
    .s$II[.s$EVID == 1] <- 24
    .expectSame(.both(.mod(), .s))
    .s$RATE <- 0
    .s$RATE[.s$EVID == 1] <- 160
    .expectSame(.both(.mod(), .s))
  })

  test_that("a t (fixed df) and a Cauchy endpoint, an initial value with an eta", {
    .skipAdj()
    .d <- .theo()
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dt(5)"), .d))
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dcauchy()"), .d))
    .ic <- .mod(extra = "tc0 <- -1; eta.c0 ~ 0.1;", ic = "center(0) <- exp(tc0 + eta.c0)")
    .expectSame(.both(.ic, .d))
  })

  test_that("four threads give the one-thread gradient, adjoint and forward alike", {
    .skipAdj()
    .a <- .both(.mod(), .theo(), cores = 1L)
    .b <- .both(.mod(), .theo(), cores = 4L)
    .expectSame(.b)
    expect_equal(.b$adj$g$gradient, .a$adj$g$gradient, tolerance = 1e-9)
  })

  test_that("two fits in a row with different models, an interrupted fit, and a fit after it: each gradient is its own", {
    .skipAdj()
    .a <- .both(.mod(), .theo())
    .p <- .both(.mod(err = "cp ~ add(add.sd) + prop(prop.sd)", sd = "add.sd <- 0.7; prop.sd <- 0.1"), .theo())
    .expectSame(.p)
    # the first fit's gradient again, after the second fit loaded its own list
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .mod(),
      .theo(),
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        etaPolish = "none",
        sigdig = 8,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
      )
    )))
    .g1 <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
    .bad <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      gr(par)
      stop("interrupted")
    }
    expect_error(
      suppressMessages(suppressWarnings(nlmixr2(
        .mod(err = "cp ~ add(add.sd) + prop(prop.sd)", sd = "add.sd <- 0.7; prop.sd <- 0.1"),
        .theo(),
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 5L,
          outerOpt = .bad,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
        )
      ))),
      "interrupted"
    )
    .g2 <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
    expect_equal(.g2$gradient, .g1$gradient, tolerance = 1e-12)
    expect_equal(.g1$gradient, .a$adj$g$gradient, tolerance = 1e-8)
  })
  # the one-sweep outer Hessian (control$hessian() of an outerOpt that calls it at the start point), and the central
  # difference of the gradient there
  .hess <- function(mod, dat, nocb = FALSE) {
    withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
    .st <- new.env()
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      fn(par)
      .st$h <- tryCatch(control$hessian(par), error = function(e) conditionMessage(e))
      .d <- 1e-4 * pmax(1, abs(par))
      .st$fd <- vapply(
        seq_along(par),
        function(.j) {
          .e <- replace(numeric(length(par)), .j, .d[.j])
          fn(par + .e)
          .gp <- gr(par + .e)
          fn(par - .e)
          .gm <- gr(par - .e)
          (.gp - .gm) / (2 * .d[.j])
        },
        numeric(length(par))
      )
      list(x = par, par = par, convergence = 0L, message = "", objective = 0)
    }
    .rx <- list(method = "liblsoda", atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    if (nocb) {
      .rx$covsInterpolation <- "nocb"
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      dat,
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        etaPolish = "none",
        sigdig = 10,
        maxInnerIterations = 300L,
        outerOpt = .probe,
        rxControl = do.call(rxode2::rxControl, .rx)
      )
    )))
    list(h = .st$h, fd = .st$fd, s = .f$env$.foceiGradPooledSetup)
  }
  # (the sweep's companion is compiled; the limit: the central difference of the gradient, step 1e-4)
  .expectSameH <- function(r, tolerance = 1e-3) {
    expect_true(is.matrix(r$h))
    expect_false(is.null(r$s$hsTrans))
    expect_equal(r$h, t(r$h), tolerance = 1e-8)
    expect_lt(max(abs(r$h - r$fd)) / max(abs(r$fd)), tolerance)
  }
  .sink <- function() {
    # four etas; add.sd read by an ODE (it keeps its states); an initial value with a theta; a theta read only by cp
    .mod(
      extra = "wcl <- 0.5; tc0 <- -1; tb <- 0.2; eta.ka ~ 0.2; eta.b ~ 0.1;",
      ka = "exp(tka + eta.ka)",
      cl = "exp(tcl + eta.cl + wcl * log(TV / 70))",
      ode = " * (1 + 0.01 * add.sd)",
      ic = "center(0) <- exp(tc0)",
      cp = "center / v * exp(tb + eta.b)"
    )
  }

  test_that("outer Hessian: four etas, odd thetas, covariate (locf, nocb), ss = 2", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .d <- .theo()
    .d$TV <- .d$WT * (1 + 0.03 * .d$TIME)
    .expectSameH(.hess(.sink(), .d))
    # next observation carried backward
    .expectSameH(.hess(.sink(), .d, nocb = TRUE))
    # a bolus into a state that was dosed before (ss = 2)
    .s <- .d
    .s$SS <- 0L
    .s$II <- 0
    .o <- .s[.s$EVID == 1, ]
    .o$TIME <- 6
    .o$SS <- 2L
    .o$II <- 24
    .s$SS[.s$EVID == 1] <- 1L
    .s$II[.s$EVID == 1] <- 12
    .s <- rbind(.s, .o)
    .expectSameH(.hess(.sink(), .s[order(.s$ID, .s$TIME, -.s$EVID), ]))
  })

  test_that("outer Hessian: one eta, censoring, a t error", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .m1 <- eval(parse(
      text = "function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.7 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }"
    ))
    .expectSameH(.hess(.m1, .theo()))
    .c <- .theo()
    .c$CENS <- 0L
    .c$CENS[.c$EVID == 0 & .c$DV < 1.5] <- 1L
    .c$DV[.c$CENS == 1L] <- 1.5
    .expectSameH(.hess(.mod(), .c))
    .expectSameH(.hess(.mod(err = "cp ~ add(add.sd) + dt(5)"), .theo()))
  })

  test_that("outer Hessian: a Bernoulli and a negative binomial ll()", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .ll <- function(par, ll) {
      eval(parse(
        text = sprintf(
          "function() {
        ini({ tka <- 0.3; tcl <- 1.2; tv <- 3; tb <- -0.5; ts <- 0.3; %s eta.cl ~ 0.2; eta.b ~ 0.3 })
        model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
          d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v; %s })
      }",
          par,
          ll
        )
      ))
    }
    .d <- .theo()
    .d$DV <- ifelse(.d$EVID == 0, as.numeric(.d$DV > 5), 0)
    .b <- .ll("", "p <- 1 / (1 + exp(-(tb + eta.b + ts * cp))); ll(err) ~ DV * log(p) + (1 - DV) * log(1 - p)")
    .expectSameH(.hess(.b, .d))
    .d$DV <- ifelse(.d$EVID == 0, round(.theo()$DV), 0)
    .n <- .ll(
      "tr <- 0.5;",
      paste(
        "r <- exp(tr); mu <- exp(tb + eta.b + ts * cp)",
        "ll(err) ~ lgamma(DV + r) - lgamma(r) - lgamma(DV + 1) + r * log(r / (r + mu)) + DV * log(mu / (r + mu))",
        sep = "; "
      )
    )
    .expectSameH(.hess(.n, .d), tolerance = 1e-2)
  })

  test_that("outer Hessian: a compartment switched off (EVID = 2) is declined, with a reason", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .d <- .theo()
    .o <- .d[.d$EVID == 0 & .d$TIME > 5 & .d$TIME < 6.5, ]
    .o$EVID <- 2L
    .o$CMT <- -1L
    .o$DV <- NA_real_
    .o$TIME <- .o$TIME + 0.01
    .d <- rbind(.d, .o)
    .r <- .hess(.mod(), .d[order(.d$ID, .d$TIME), ])
    expect_true(is.character(.r$h))
  })
})
