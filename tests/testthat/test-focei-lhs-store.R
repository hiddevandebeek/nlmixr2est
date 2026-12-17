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

  # an ODE inner model can be a peer of the installed one: rxode2 then keeps no rows, so the
  # old read runs and the fit must not change
  test_that("ODE FOCEi: the fit does not change with the option", {
    skip_on_cran()
    .lhsStoreCheck(.lhsStoreOde, FALSE, read = FALSE)
    .lhsStoreCheck(.lhsStoreOde, TRUE, read = FALSE)
  })
})
