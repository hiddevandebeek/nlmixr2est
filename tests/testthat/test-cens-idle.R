nmTest({
  test_that("CENS / LIMIT columns that censor no row change nothing", {
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    d$CENS <- 0L
    d$LIMIT <- NA_real_
    ctl <- laplaceControl(print = 0, fast = TRUE, outerOpt = "trust", covMethod = "r")
    plain <- .nlmixr(one, nlmixr2data::theo_sd, "laplace", ctl)
    idle <- suppressWarnings(.nlmixr(one, d, "laplace", ctl))
    expect_equal(idle$objf, plain$objf)
    # the same route: nothing declined, and no more gradient evaluations
    expect_equal(idle$env$declines, plain$env$declines)
    expect_equal(sum(idle$env$covEvals), sum(plain$env$covEvals))
    expect_false(any(grepl("declined", idle$runInfo)))
    expect_false(any(c("CENS", "LIMIT") %in% names(idle$env$dataSav)))
  })

  test_that("CENS / LIMIT columns that censor a row are kept", {
    d <- data.frame(CENS = c(0, 0), LIMIT = c(NA, NA), DV = 1:2)
    expect_named(.foceiDropIdleCens(d, character(0)), "DV")
    expect_named(.foceiDropIdleCens(transform(d, CENS = c(0, 1)), character(0)), names(d))
    # M2: a finite LIMIT on a row that is not censored
    expect_named(.foceiDropIdleCens(transform(d, LIMIT = c(NA, 0)), character(0)), names(d))
    # a model covariate of that name stays
    expect_named(.foceiDropIdleCens(d, "CENS"), c("CENS", "DV"))
  })
})
