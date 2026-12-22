# An eta (or theta) on rate(), dur(), f() or alag() of a linCmt() compartment with the default eventSens = "jump":
# the fit must equal that of the same model written as ODEs.
nmTest({
  .mod <- function(lin, dose) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.5; tv <- 1.4; eta.cl ~ 0.06; eta.p ~ 0.09; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n ",
        if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
        "\n ",
        dose,
        "\n cp ~ add(add.sd) })\n}"
      )
    ))
  }
  .data <- function(rate, ss) {
    .tm <- c(0.4, 1.3, 2.9, 5.2, 8.3, 11.1)
    .sc <- c(-0.35, 0.1, 0.3, -0.1)
    do.call(
      rbind,
      lapply(1:4, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 60, RATE = rate, II = 12 * ss, SS = ss, EVID = 1, CMT = 1, DV = NA),
          data.frame(
            ID = i,
            TIME = .tm,
            AMT = 0,
            RATE = 0,
            II = 0,
            SS = 0,
            EVID = 0,
            CMT = 1,
            DV = 11 * exp(-0.12 * .tm + .sc[i]) + 0.2 * cos(3 * .tm)
          )
        )
      })
    )
  }
  .fit <- function(lin, dose, data, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      .mod(lin, dose),
      data,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10),
        ...
      )
    )))
  }

  .cases <- list(
    list("rate(central) <- exp(2.7 + eta.p)", -1, 0),
    list("rate(central) <- exp(2.7 + eta.p)", -1, 1),
    list("dur(central) <- exp(0.8 + eta.p)", -2, 0),
    list("dur(central) <- exp(0.8 + eta.p)", -2, 1),
    list("f(central) <- exp(-0.3 + eta.p)", 20, 0),
    list("f(central) <- exp(-0.3 + eta.p)", 20, 1),
    list("alag(central) <- exp(-0.6 + eta.p)", 20, 1)
  )
  for (.c in .cases) {
    test_that(paste0("linCmt() etas equal the ODE model's: ", .c[[1]], ", ss = ", .c[[3]]), {
      .d <- .data(.c[[2]], .c[[3]])
      .l <- .fit(TRUE, .c[[1]], .d, maxOuterIterations = 0L, sigdig = 6)
      .o <- .fit(FALSE, .c[[1]], .d, maxOuterIterations = 0L, sigdig = 6)
      expect_gt(sd(.o$eta$eta.p), 0.01)
      expect_equal(.l$eta$eta.p, .o$eta$eta.p, tolerance = 1e-3)
      expect_equal(.l$objf, .o$objf, tolerance = 1e-5)
    })
  }

  test_that("only the etas without a closed-form term are differenced", {
    .flags <- function(dose, evid) {
      .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod(TRUE, dose)))
      .foceiEventEtaData(suppressMessages(.ui$foceiModel), evid)
    }
    .f <- "f(central) <- exp(-0.3 + eta.p)"
    expect_equal(.flags(.f, c(101, 0)), c(0L, 0L))
    expect_equal(.flags(.f, c(10101, 0)), c(0L, 1L))
    .lag <- "alag(central) <- exp(-0.6 + eta.p)"
    expect_equal(.flags(.lag, c(110, 10101, 0)), c(0L, 0L))
    expect_equal(.flags(.lag, c(10110, 0)), c(0L, 1L))
    expect_equal(.flags("rate(central) <- exp(2.7 + eta.p)", 0), c(0L, 1L))
  })

  test_that("nlm moves a theta that enters only a dose of a linCmt() compartment", {
    .m <- function(lin) {
      eval(parse(
        text = paste0(
          "function() {\n ini({ tcl <- -0.5; tv <- 1.4; tr <- 2.2; add.sd <- 0.4 })\n",
          " model({ cl <- exp(tcl); v <- exp(tv)\n rate(central) <- exp(tr)\n ",
          if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
          "\n cp ~ add(add.sd) })\n}"
        )
      ))
    }
    .f <- lapply(c(TRUE, FALSE), function(lin) {
      suppressMessages(suppressWarnings(nlmixr2(
        .m(lin),
        .data(-1, 0),
        "nlm",
        nlmControl(print = 0L, covMethod = "", calcTables = FALSE)
      )))
    })
    expect_gt(abs(.f[[2]]$theta[["tr"]] - 2.2), 0.01)
    expect_equal(.f[[1]]$objf, .f[[2]]$objf, tolerance = 1e-3)
  })
})
