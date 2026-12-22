# linCmt() with a time-varying covariate and an eta on alag(): the checks that turn the sensitivity carry off read
# the regimen, which classic event ids (EVID 110, 10101) carry in the id itself
nmTest({
  .mod <- function(lin) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.5; tv <- 1.4; eta.cl ~ 0.06; eta.p ~ 0.09; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl + eta.cl + 0.75 * log(WT / 70)); v <- exp(tv)\n alag(central) <- exp(-0.6 + eta.p)\n ",
        if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
        "\n cp ~ add(add.sd) })\n}"
      )
    ))
  }
  .data <- function(evid, amt, off = NULL) {
    .tm <- c(0.4, 1.3, 2.9, 5.2, 8.3, 11.1)
    .sc <- c(-0.35, 0.1, 0.3, -0.1)
    .r <- do.call(
      rbind,
      lapply(1:4, function(i) {
        .w <- 50 + 6 * i
        rbind(
          data.frame(ID = i, TIME = 0, AMT = amt, II = if (evid == 110) 12 else 0, EVID = evid, DV = NA, WT = .w),
          if (!is.null(off)) data.frame(ID = i, TIME = off, AMT = -amt, II = 0, EVID = evid, DV = NA, WT = .w),
          data.frame(
            ID = i,
            TIME = .tm,
            AMT = 0,
            II = 0,
            EVID = 0,
            DV = 11 * exp(-0.12 * .tm + .sc[i]) + 0.2 * cos(3 * .tm),
            WT = .w + 3 * .tm
          )
        )
      })
    )
    .r[order(.r$ID, .r$TIME), ]
  }
  .objf <- function(lin, data) {
    suppressMessages(suppressWarnings(nlmixr2(
      .mod(lin),
      data,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        sigdig = 6,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10)
      )
    )))$objf
  }

  test_that("classic steady-state and infusion ids give the ODE model's objective", {
    .ss <- .data(110, 60)
    expect_equal(.objf(TRUE, .ss), .objf(FALSE, .ss), tolerance = 1e-5)
    .inf <- .data(10101, 20, off = 3.4)
    expect_equal(.objf(TRUE, .inf), .objf(FALSE, .inf), tolerance = 1e-5)
  })

  test_that("the regimen check decodes classic ids", {
    .d <- .rxFoceiCarryDoseRows(data.frame(evid = c(110, 10101, 201, 0, 1), amt = 1, cmt = 1, rate = 0, ss = 0))
    expect_equal(.d$SS, c(1, 0, 0, 0))
    expect_equal(.d$RATE, c(0, 1, 0, 0))
    expect_equal(.d$CMT, c(1, 1, 2, 1))
  })
})
