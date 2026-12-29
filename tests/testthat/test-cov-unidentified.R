# Thetas that the data cannot tell apart get no covariance (#2663, #2664)
nmTest({
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- 0.1
      eta.ka ~ 0.09
      eta.cl ~ 0.09
      eta.v ~ 0.09
      eta.f ~ 0.09
      prop.sd <- 0.15
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      fdepot <- exp(tf + eta.f)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- fdepot
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  # thetas that multiply
  .mult <- function() {
    ini({
      tka <- 0.45
      tcl <- c(0, 2.7)
      tv <- c(0, 31.5)
      tf <- c(0, 1.1)
      eta.ka ~ 0.09
      eta.cl ~ 0.09
      eta.v ~ 0.09
      prop.sd <- 0.15
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- tcl * exp(eta.cl)
      v <- tv * exp(eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- tf
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  .data <- function(model, ...) {
    d <- rxode2::et(amt = 100, ii = 24, addl = 1, ...)
    d <- rxode2::et(d, c(0.5, 1, 2, 4, 6, 8, 12, 24, 36, 48))
    d <- as.data.frame(rxode2::et(d, id = 1:12))
    d$DV <- NA_real_
    s <- rxode2::rxWithSeed(7, rxode2::rxSolve(model, d, addDosing = FALSE, returnType = "data.frame"))
    d$DV[d$evid %in% 0] <- s$sim
    d
  }
  .fit <- function(model, data, est = "focei", control = NULL, ..., penalty = NULL) {
    if (is.null(control)) {
      .ctl <- switch(
        est,
        foce = foceControl,
        mfocei = mfoceiControl,
        laplace = laplaceControl,
        agq = agqControl,
        foceiControl
      )
      control <- .ctl(print = 0L, calcTables = FALSE, ...)
    }
    suppressWarnings(suppressMessages(
      if (is.null(penalty)) {
        nlmixr2(model, data, est, control)
      } else {
        nlmixr2(model, data, est, control, likPenalty = penalty)
      }
    ))
  }
  .said <- "no covariance: tcl, tf, tv collinear"
  .expectNone <- function(f, info = NULL) {
    expect_null(f$cov, info = info)
    expect_true(.said %in% f$runInfo, info = info)
  }
  # the model reads as if the thetas scaled together, the objective says they do not
  .expectKept <- function(f) {
    .ini <- f$ui$iniDf
    .vars <- .ini$ntheta[!is.na(.ini$ntheta) & !.ini$fix]
    expect_gt(length(.scaleUnidentified(f$ui, getData(f), .vars)), 0)
    expect_null(f$env$covUnidentified)
    expect_true(is.matrix(f$cov))
  }

  test_that("thetas that only scale together get no standard errors", {
    d <- .data(.m)
    for (on in c(FALSE, TRUE)) {
      .expectNone(.covSite(".foceiCovUnidentifiedWarn", .fit(.m, d, sensScale = on)), on)
    }
    for (est in c("foce", "laplace", "agq")) {
      .expectNone(.fit(.m, d, est = est), est)
    }
    .expectNone(.fit(.mult, .data(.mult)), "multiply")
    .expectNone(.fit(.m, d, est = "mfocei"), "mfocei")
    .expectNone(.fit(.m, .data(.m, dur = 2)), "duration")
    for (cov in c("imp", "sa")) {
      .expectNone(.fit(.m, d, covMethod = cov), cov)
    }
  })

  test_that("the verdict is local to the fit", {
    d <- .data(.m)
    f <- .fit(.m, d)
    .expectNone(f)
    expect_false(exists(".covScaleFind", envir = f$env))
    # the control of the fit still asks for a covariance
    f2 <- .fit(suppressMessages(rxode2::ini(.m, tf <- fix(0.1))), d, control = f$control)
    expect_true(is.matrix(f2$cov))
    # a parameter that the covariance holds is as good as a fixed one
    f3 <- .fit(.m, d, covMethod = "r", covFull = FALSE, skipCov = c(FALSE, FALSE, FALSE, TRUE, FALSE))
    expect_true(is.matrix(f3$cov))
  })

  test_that("a prior or a penalty on one of them keeps the covariance", {
    d <- .data(.m)
    .expectKept(.fit(suppressMessages(rxode2::ini(.m, prior(tv) ~ dnorm(3.45, 0.5))), d))
    .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tf", par = 50, inObjf = TRUE))
    .expectKept(.fit(.m, d, penalty = .pen))
  })

  test_that("a model that only looks as if it scaled keeps its covariance", {
    d <- nlmixr2data::theo_sd
    .lag <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        cp <- 0.5 * c0 + 0.5 * lag(c0)
        cp ~ add(add.sd)
      })
    }
    .matExp <- function() {
      ini({
        tka <- 0.45
        tcl <- 1.0
        tv <- 3.45
        eta.ka ~ 0.09
        add.sd <- 0.7
      })
      model({
        matExp()
        k_depot_central <- exp(tka + eta.ka)
        k_central_output <- exp(tcl) / exp(tv)
        cp <- central / exp(tv)
        cp ~ add(add.sd)
      })
    }
    # evid = 6 multiplies the amount by f * amt
    .iv <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tf <- 0.1
        eta.cl ~ 0.09
        eta.v ~ 0.09
        prop.sd <- 0.15
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(center) <- -cl / v * center
        f(center) <- exp(tf)
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .d6 <- rxode2::et(amt = 100)
    .d6 <- rxode2::et(.d6, amt = 2, evid = 6, time = 24)
    .d6 <- as.data.frame(rxode2::et(rxode2::et(.d6, c(0.5, 1, 2, 4, 8, 12, 24, 36, 48)), id = 1:12))
    .d6$DV <- NA_real_
    .d6$DV[.d6$evid == 0] <-
      rxode2::rxWithSeed(7, rxode2::rxSolve(.iv, .d6, addDosing = FALSE, returnType = "data.frame"))$sim
    .expectKept(.fit(.lag, d))
    .expectKept(.fit(.matExp, d))
    .expectKept(.fit(.iv, .d6))
  })

  test_that("an ar() correlation that shares a theta identifies it", {
    .ar <- function() {
      ini({
        tka <- 0.45
        tcl <- 0.5
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
        tcor <- 0.5
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl) * exp(tcor)
        v <- exp(tv)
        corv <- expit(tcor)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + ar(corv)
      })
    }
    .expectKept(.fit(.ar, nlmixr2data::theo_sd))
  })
})
