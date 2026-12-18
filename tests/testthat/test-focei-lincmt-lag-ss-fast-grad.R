nmTest({
  # A modeled lag on a linCmt() dose: the second-order linCmt() reads do not follow it,
  # and the analytic (fast = TRUE) gradient built on them was off by up to 1 % in the
  # residual-error entry (and more with a steady-state dose) while the objective agreed.
  # Such a model now declines the analytic outer gradient (no second-order reads), like an f() or cmt(0) model.
  .lagModels <- function(lag = TRUE) {
    .ini <- paste0(
      "ini({tcl <- 0.5; tv <- 2; tka <- 0.1; ",
      if (lag) "tlag <- -1; ",
      "add.sd <- 0.2; eta.cl ~ 0.1; eta.v ~ 0.1})"
    )
    .lagLine <- if (lag) "alag(depot) <- exp(tlag)" else ""
    .lin <- paste0(
      "function() {",
      .ini,
      "; model({cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka); ",
      .lagLine,
      "; cp <- linCmt(); cp ~ add(add.sd)})}"
    )
    .ode <- paste0(
      "function() {",
      .ini,
      "; model({cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka); ",
      .lagLine,
      "; d/dt(depot) <- -ka*depot; d/dt(central) <- ka*depot - cl/v*central; ",
      "cp <- central/v; cp ~ add(add.sd)})}"
    )
    list(lin = eval(parse(text = .lin)), ode = eval(parse(text = .ode)))
  }

  .lagData <- function(ss) {
    .ev <- rxode2::et(amt = 100, cmt = "depot", ii = if (ss) 24 else 0, ss = if (ss) 1L else 0L) |>
      rxode2::et(c(1, 2, 4, 6, 9, 12, 18, 23)) |>
      rxode2::et(id = 1:12)
    .sim <- rxode2::rxWithSeed(
      7,
      as.data.frame(rxode2::rxSolve(.lagModels()$ode, .ev, addDosing = TRUE))
    )
    data.frame(
      id = .sim$id,
      time = .sim$time,
      amt = ifelse(is.na(.sim$amt), 0, .sim$amt),
      evid = .sim$evid,
      cmt = ifelse(.sim$evid == 1, "depot", "central"),
      ii = ifelse(.sim$evid == 1 & ss, 24, 0),
      ss = ifelse(.sim$evid == 1 & ss, 1L, 0L),
      dv = ifelse(.sim$evid == 1, NA_real_, .sim$sim)
    )
  }

  test_that("a modeled lag on a linCmt() model keeps it off the analytic second-order route", {
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    expect_true(.foceiLinCmtOuterNoSecondOrder(rxode2::rxode2(.lagModels(TRUE)$lin)))
    expect_false(.foceiLinCmtOuterNoSecondOrder(rxode2::rxode2(.lagModels(FALSE)$lin)))
    expect_false(.foceiLinCmtOuterNoSecondOrder(rxode2::rxode2(.lagModels(TRUE)$ode)))
  })

  for (.ss in c(FALSE, TRUE)) {
    test_that(
      paste0("linCmt() with a lag", if (.ss) " and ss doses" else "", ": no analytic gradient, ODE objective"),
      {
        skip_on_cran()
        skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
        .d <- .lagData(.ss)
        .m <- .lagModels(TRUE)
        .ctl <- foceiControl(
          fast = TRUE,
          maxOuterIterations = 0,
          covMethod = "",
          print = 0,
          calcTables = FALSE,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
        )
        .fl <- suppressMessages(nlmixr2(.m$lin, .d, "focei", control = .ctl))
        .fo <- suppressMessages(nlmixr2(.m$ode, .d, "focei", control = .ctl))
        # the ODE twin keeps the analytic gradient (checked against the objective's
        # finite difference by the fast-gradient tests); the linCmt() model declines
        expect_null(.foceiGradDirect(.fl))
        expect_false(is.null(.foceiGradDirect(.fo)))
        expect_lt(abs(.fl$objf - .fo$objf) / abs(.fo$objf), 1e-6)
      }
    )
  }
})
