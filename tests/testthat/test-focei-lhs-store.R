# FOCEi reads each record's lhs row from rxode2's store of the solve (rxLhsStoreSet(),
# slot 147) instead of running calc_lhs a second time; the fit is the same either way
nmTest({
  .lhsStoreFocei <- function(model, data, store, fast) {
    withr::local_options(nlmixr2est.lhsStoreFocei = store)
    foceiLhsStoreN_(TRUE)
    .ctl <- foceiControl(print = 0, covMethod = "", calcTables = FALSE, fast = fast,
                         maxOuterIterations = 8, maxInnerIterations = 20, etaPolish = "none")
    .f <- suppressMessages(suppressWarnings(nlmixr2(model, data, "focei", .ctl)))
    list(n = foceiLhsStoreN_(TRUE), objf = .f$objective, theta = .f$theta,
         omega = .f$omega, eta = as.matrix(.f$eta[, -1]))
  }

  .lhsStoreLinCmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ prop(prop.sd)
    })
  }

  .lhsStoreOde <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }

  .lhsStoreCheck <- function(model, fast, read = TRUE) {
    .off <- .lhsStoreFocei(model, nlmixr2data::theo_sd, FALSE, fast)
    expect_equal(.off$n, 0)
    .on <- .lhsStoreFocei(model, nlmixr2data::theo_sd, TRUE, fast)
    if (read) {
      skip_if(.on$n == 0, "rxode2 without rxLhsStoreSet()")
      expect_gt(.on$n, 0)
    }
    expect_identical(.on$objf, .off$objf)
    expect_identical(.on$theta, .off$theta)
    expect_identical(.on$omega, .off$omega)
    expect_identical(.on$eta, .off$eta)
  }

  test_that("linCmt() FOCEi: the stored lhs rows give the same fit", {
    skip_on_cran()
    .lhsStoreCheck(.lhsStoreLinCmt, FALSE)
    .lhsStoreCheck(.lhsStoreLinCmt, TRUE)
  })

  test_that("ODE FOCEi: the stored lhs rows give the same fit", {
    skip_on_cran()
    .lhsStoreCheck(.lhsStoreOde, FALSE)
    # the fast fit solves the inner model on a re-based CMT table: no rows are read
    .lhsStoreCheck(.lhsStoreOde, TRUE, read = FALSE)
  })

  # lambda changes from record to record with a time-varying covariate: the walk needs each
  # record's own value, which the solve left only for the last record
  test_that("a covariate-dependent lambda is read per record, not from the last one", {
    skip_on_cran()
    .tv <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        lam <- 0.2 + 0.5 * TV
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) + boxCox(lam)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$TV <- .d$TIME / 24
    .off <- .lhsStoreFocei(.tv, .d, FALSE, FALSE)
    .on <- .lhsStoreFocei(.tv, .d, TRUE, FALSE)
    expect_equal(.on$n, 0)
    expect_identical(.on$objf, .off$objf)
    expect_identical(.on$theta, .off$theta)
    # the same model with a constant lambda reads the rows
    .cst <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        lam <- 0.2
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) + boxCox(lam)
      })
    }
    .con <- .lhsStoreFocei(.cst, .d, TRUE, FALSE)
    expect_gt(.con$n, 0)
  })
})
