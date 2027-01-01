nmTest({
  test_that("laplace with lnorm(): a prediction of 0 is flat in the etas (#2711)", {
    skip_if_not(exists(".rxLogPredQuote", envir = asNamespace("rxode2")))
    .ode <- function() {
      ini({
        tcl <- 1
        tv <- 3.2
        eta.cl ~ 0.09
        eta.v ~ 0.04
        prop.sd <- 0.15
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(central) <- -cl / v * central
        cp <- central / v
        cp ~ lnorm(prop.sd)
      })
    }
    .lin <- function() {
      ini({
        tcl <- 1
        tv <- 3.2
        eta.cl ~ 0.09
        eta.v ~ 0.04
        prop.sd <- 0.15
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ lnorm(prop.sd)
      })
    }
    set.seed(1)
    .t <- c(1, 2, 4, 8, 12)
    # the first record of each subject is an observation ahead of the dose: a prediction of 0
    .d <- do.call(
      rbind,
      lapply(1:6, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, 1, 1 + .t),
          EVID = c(0, 1, 0 * .t),
          AMT = c(0, 100, 0 * .t),
          DV = c(0.5, 0, 4 * exp(-0.11 * .t) * exp(rnorm(5, 0, 0.15)))
        )
      })
    )
    for (.fast in c(FALSE, TRUE)) {
      .f <- lapply(list(.ode, .lin), function(.m) {
        .nlmixr(
          .m,
          .d,
          "laplace",
          laplaceControl(print = 0L, calcTables = FALSE, covMethod = "", maxOuterIterations = 0L, fast = .fast)
        )
      })
      expect_equal(.f[[1]]$objf, .f[[2]]$objf, tolerance = 1e-8)
      if (.fast) {
        expect_equal(nlmixr2ObjGrad(.f[[1]])$gradient, nlmixr2ObjGrad(.f[[2]])$gradient, tolerance = 1e-5)
      }
    }
  })
})
