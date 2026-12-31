test_that("freezeFlatTheta fixes a theta that cannot move the objective (#1382)", {
  skip_on_cran()
  dead <- function() {
    ini({
      tka <- 0.5
      tcl <- -3
      tv <- 3
      tdead <- 1
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      junk <- tdead * 2
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  fit <- suppressMessages(nlmixr2(
    dead,
    nlmixr2data::theo_sd,
    "focei",
    control = foceiControl(print = 0, freezeFlatTheta = TRUE, calcTables = FALSE)
  ))
  expect_true(any(grepl("'tdead' has a flat gradient", fit$runInfo, fixed = TRUE)))
  expect_equal(unname(fit$theta["tdead"]), 1)
  expect_true(fit$iniDf$fix[fit$iniDf$name == "tdead"])
  expect_false("tdead" %in% colnames(fit$cov))
  expect_true(abs(fit$theta["tcl"] - (-3)) > 0.5)
  expect_true(abs(fit$theta["tka"] - 0.5) > 0.01)

  withr::with_options(list(nlmixr2.retryFocei = FALSE), {
    fit2 <- suppressMessages(nlmixr2(
      dead,
      nlmixr2data::theo_sd,
      "focei",
      control = foceiControl(print = 0, freezeFlatTheta = TRUE, calcTables = FALSE)
    ))
  })
  expect_equal(unname(fit2$theta["tdead"]), 1)
  expect_true(fit2$iniDf$fix[fit2$iniDf$name == "tdead"])
})

test_that("freezeFlatTheta leaves a model whose thetas are all used alone", {
  skip_on_cran()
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
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  fit <- suppressMessages(nlmixr2(
    one,
    nlmixr2data::theo_sd,
    "focei",
    control = foceiControl(print = 0, freezeFlatTheta = TRUE, calcTables = FALSE)
  ))
  expect_false(any(grepl("flat gradient", fit$runInfo, fixed = TRUE)))
  expect_false(any(fit$iniDf$fix))
})

test_that("freezeFlatTheta is validated", {
  expect_false(foceiControl()$freezeFlatTheta)
  expect_error(foceiControl(freezeFlatTheta = NA))
})

test_that("freezeFlatTheta with fast = TRUE keeps the exact covariance R", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tflat <- 0.5
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + 0 * tflat)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  f <- suppressWarnings(suppressMessages(nlmixr2(
    one.cmt,
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(
      print = 0L,
      fast = TRUE,
      covGrad = TRUE,
      freezeFlatTheta = TRUE,
      covMethod = "r",
      rxControl = rxode2::rxControl(cores = 1L)
    )
  )))
  expect_true(f$ui$iniDf$fix[f$ui$iniDf$name == "tflat"])
  # the set-up built before the freeze mapped every later theta onto its neighbour: R was
  # singular and the finite-difference covariance replaced it without a word
  expect_true(isTRUE(f$env$covRGrad))
  # "s" or "|r|" would mean R was not usable
  expect_match(f$covMethod, "^r")
  # the same covariance as with the flat theta fixed by hand
  g <- suppressWarnings(suppressMessages(nlmixr2(
    rxode2::ini(rxode2::rxode2(one.cmt), tflat <- fix(0.5)),
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(print = 0L, fast = TRUE, covGrad = TRUE, covMethod = "r", rxControl = rxode2::rxControl(cores = 1L))
  )))
  .se <- function(x) sqrt(diag(x$cov))[c("tka", "tcl", "tv", "add.sd")]
  expect_equal(f$objf, g$objf, tolerance = 1e-6)
  expect_equal(.se(f), .se(g), tolerance = 1e-3)
})
