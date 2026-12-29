# A failed FOCEi covariance step names the parameters at fault (#1398)
nmTest({
  skip_on_cran()

  test_that("a theta the data cannot inform is named when the covariance step fails", {
    # tz never enters the prediction, so S (built from gradients) has an exact zero row
    .one <- function() {
      ini({
        tcl <- log(2)
        tz <- log(0.5)
        tv <- log(30)
        eta.v ~ 0.1
        add.sd <- 0.5
      })
      model({
        cl <- exp(tcl) + (t > 1e9) * exp(tz)
        v <- exp(tv + eta.v)
        ke <- cl / v
        d / dt(center) <- -ke * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .one,
      nlmixr2data::theo_sd,
      "focei",
      control = foceiControl(print = 0, covMethod = "s", covFull = FALSE, calcTables = FALSE)
    )))
    expect_identical(.fit$covMethod, "failed")
    expect_true("covariance step failed: tz uninformed" %in% .fit$runInfo)
  })

  test_that("too few subjects for the S matrix is said, and a healthy fit is unchanged", {
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .two,
      .d[.d$ID %in% c(1, 2), ],
      "focei",
      control = foceiControl(print = 0, covMethod = "s", covFull = FALSE, calcTables = FALSE)
    )))
    expect_identical(.fit$covMethod, "failed")
    expect_true("covariance step failed: 2 subjects < 4 parameters" %in% .fit$runInfo)
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .two,
      .d,
      "focei",
      control = foceiControl(print = 0, covFull = FALSE, calcTables = FALSE)
    )))
    expect_identical(.fit$covMethod, "r,s")
    expect_false(any(grepl("not PD|covariance step failed", .fit$runInfo)))
  })
})

nmTest({
  test_that("thetas that only scale together get no standard errors (#2663)", {
    m <- function() {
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
    d <- rxode2::et(amt = 100, ii = 24, addl = 1)
    d <- rxode2::et(d, c(0.5, 1, 2, 4, 6, 8, 12, 24, 36, 48))
    d <- as.data.frame(rxode2::et(d, id = 1:12))
    d$DV <- NA_real_
    s <- rxode2::rxWithSeed(7, rxode2::rxSolve(m, d, addDosing = FALSE, returnType = "data.frame"))
    d$DV[d$evid %in% 0] <- s$sim
    fit <- function(model, on) {
      suppressWarnings(suppressMessages(
        nlmixr2(model, d, "focei", foceiControl(print = 0L, calcTables = FALSE, sensScale = on))
      ))
    }
    for (on in c(FALSE, TRUE)) {
      f <- .covSite(".foceiCovSkipUnidentified", fit(m, on))
      expect_null(f$cov, info = on)
      expect_true(any(grepl("tcl, tv, tf collinear", f$runInfo, fixed = TRUE)), info = on)
    }
    # with the bioavailability fixed the others can be told apart
    f <- fit(suppressMessages(rxode2::ini(m, tf <- fix(0.1))), FALSE)
    expect_true(is.matrix(f$cov))
  })

  test_that("a nearly singular information matrix keeps its covariance (#2663)", {
    m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        b1 <- 0.001
        b2 <- 0.001
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + b1 * X1 + b2 * X2)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    d$X1 <- d$WT - 70
    # two covariates that are almost the same
    d$X2 <- d$X1 + 0.1 * ((as.integer(as.character(d$ID)) %% 3) - 1)
    f <- suppressWarnings(suppressMessages(
      nlmixr2(m, d, "focei", foceiControl(print = 0L, calcTables = FALSE, covMethod = "analytic"))
    ))
    expect_identical(f$covMethod, "analytic (full)")
    expect_true(all(is.finite(sqrt(diag(f$cov)))))
  })
})
