nmTest({
  # The FOCE/FOCEI adjointGrad's compiled Jacobian companion (the gradient's and the sweep Hessian's): the adjoint
  # gradient against the forward gradient, and the sweep Hessian against the central difference of the gradient, at
  # solver tolerance 1e-10.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mod <- function(err = "cp ~ add(add.sd) + prop(prop.sd)", sd = "add.sd <- 0.7; prop.sd <- 0.1") {
    eval(parse(
      text = sprintf(
        "function() {
           ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; %s })
           model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
             d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
             cp <- center / v; %s })
         }",
        sd,
        err
      )
    ))
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  .rx <- function() {
    rxode2::rxControl(
      method = "liblsoda",
      atol = 1e-10,
      rtol = 1e-10,
      atolSens = 1e-10,
      rtolSens = 1e-10,
      cores = 1L
    )
  }
  # one fit per route: the gradient at a point away from the estimates and the sweep Hessian at the start point
  .one <- function(mod, dat, on) {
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
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      dat,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        adjointGrad = on,
        etaPolish = "none",
        sigdig = 10,
        maxInnerIterations = 300L,
        outerOpt = .probe,
        rxControl = .rx()
      )
    )))
    .g <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
    list(g = .g, h = .st$h, fd = .st$fd, s = .f$env$.foceiGradPooledSetup)
  }
  .both <- function(mod, dat) list(adj = .one(mod, dat, TRUE), fwd = .one(mod, dat, FALSE))
  .expectSame <- function(r, tolerance = 1e-6, hTolerance = 1e-3) {
    expect_false(is.null(r$adj$s$adjTrans))
    expect_gt(attr(r$adj$g, "nAdjSeeded"), 0L)
    expect_equal(r$adj$g$objective, r$fwd$g$objective, tolerance = 1e-6)
    .a <- r$adj$g$gradient
    .b <- r$fwd$g$gradient[names(.a)]
    expect_lt(max(abs(.a - .b)) / max(abs(.b)), tolerance)
    if (is.matrix(r$adj$h)) {
      expect_false(is.null(r$adj$s$hsTrans))
      expect_lt(max(abs(r$adj$h - r$adj$fd)) / max(abs(r$adj$fd)), hTolerance)
    }
  }

  test_that("FOCEI adjointGrad: the compiled companion gives the forward gradient and the sweep Hessian", {
    .skipAdj()
    .expectSame(.both(.mod(), .theo()))
  })

  test_that("FOCEI adjointGrad: an additive error alone", {
    .skipAdj()
    .expectSame(.both(.mod(err = "cp ~ add(add.sd)", sd = "add.sd <- 0.7"), .theo()))
  })

  test_that("a two-endpoint model (ifelse() on CMT)", {
    .skipAdj()
    .m <- function() {
      ini({
        tka <- log(1)
        tcl <- log(0.1)
        tv <- log(8)
        eta.cl ~ 0.5
        eta.v ~ 0.3
        prop.err <- 0.1
        pkadd.err <- 0.1
        temax <- logit(0.8)
        tc50 <- log(0.5)
        tkout <- log(0.05)
        te0 <- log(100)
        eta.e0 ~ .1
        pdadd.err <- 10
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        emax <- expit(temax)
        c50 <- exp(tc50)
        kout <- exp(tkout)
        e0 <- exp(te0 + eta.e0)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        PD <- 1 - emax * cp / (c50 + cp)
        effect(0) <- e0
        kin <- e0 * kout
        d/dt(effect) <- kin * PD - kout * effect
        cp ~ prop(prop.err) + add(pkadd.err)
        effect ~ add(pdadd.err) | pca
      })
    }
    .w <- nlmixr2data::warfarin
    .w <- .w[.w$id %in% unique(.w$id)[1:8], ]
    .expectSame(.both(.m, .w))
  })

  test_that("an eta in a dosing modifier (the adjoint runs)", {
    .skipAdj()
    .m <- eval(parse(
      text = "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0.4; eta.cl ~ 0.3; eta.f ~ 0.1; add.sd <- 0.7 })
        model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
          f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
          d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v; cp ~ add(add.sd) })
      }"
    ))
    .r <- .both(.m, .theo())
    expect_gt(attr(.r$adj$g, "nAdjSeeded"), 0L)
    expect_equal(.r$adj$g$gradient, .r$fwd$g$gradient[names(.r$adj$g$gradient)], tolerance = 1e-6)
  })

  test_that("a bioavailability and a lag of thetas alone", {
    .skipAdj()
    .m <- eval(parse(
      text = "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0.4; tlag <- -1; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
        model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          f(depot) <- 1 / (1 + exp(-tf)); alag(depot) <- exp(tlag)
          d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v; cp ~ add(add.sd) })
      }"
    ))
    # a lag time that reads a theta: the sweep declines (it would leave the row of tlag at zero); the gradient holds
    .r <- .both(.m, .theo())
    expect_gt(attr(.r$adj$g, "nAdjSeeded"), 0L)
    expect_equal(.r$adj$g$gradient, .r$fwd$g$gradient[names(.r$adj$g$gradient)], tolerance = 1e-6)
    expect_type(.r$adj$h, "character")
  })

  test_that("a bioavailability of a theta alone: the sweep Hessian has its row and column", {
    .skipAdj()
    .m <- eval(parse(
      text = "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0.4; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
        model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          f(depot) <- 1 / (1 + exp(-tf))
          d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v; cp ~ add(add.sd) })
      }"
    ))
    .r <- .both(.m, .theo())
    expect_true(is.matrix(.r$adj$h))
    expect_gt(max(abs(.r$adj$h[4, ])), 0)
    .expectSame(.r)
  })

  test_that("a modeled duration and a modeled rate of thetas: the sweep declines, the gradient holds", {
    .skipAdj()
    .mk <- function(mod) {
      eval(parse(
        text = sprintf(
          "function() {
            ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tm <- -0.5; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
            model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              %s
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
          }",
          mod
        )
      ))
    }
    .d <- .theo()
    .d$RATE <- ifelse(.d$EVID == 1, -2, 0)
    .r <- .both(.mk("dur(depot) <- exp(tm)"), .d)
    expect_equal(.r$adj$g$gradient, .r$fwd$g$gradient[names(.r$adj$g$gradient)], tolerance = 1e-6)
    expect_type(.r$adj$h, "character")
    .d$RATE <- ifelse(.d$EVID == 1, -1, 0)
    .r <- .both(.mk("rate(depot) <- 100 * exp(tm)"), .d)
    expect_equal(.r$adj$g$gradient, .r$fwd$g$gradient[names(.r$adj$g$gradient)], tolerance = 1e-6)
    expect_type(.r$adj$h, "character")
  })
})
