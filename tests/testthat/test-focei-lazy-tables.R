# A t / dnorm / cauchy endpoint's tables are solved by the closed-form models: the plain inner and EBE models are not
# built unless asked for, and the tables do not change.
nmTest({
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + dt(5)
    })
  }

  test_that("the closed-form solve is laid out as the plain model's", {
    .df <- data.frame(
      id = 1L,
      rx_pred_ = c(-3, -4),
      rx__sens_rx_pred__BY_ETA_1___ = c(7, 8),
      rx_r_ = c(2, 2),
      rx_pred_f_ = c(1, 2),
      rx_nu_ = 5,
      rx__sens_rx_pred_f__BY_ETA_1___ = c(0.1, 0.2),
      rx__sens_rx_r__BY_ETA_1___ = c(0, 0)
    )
    .ret <- .foceiLlikFrame(.df)
    expect_identical(names(.ret), c("id", "rx_pred_", "rx__sens_rx_pred__BY_ETA_1___", "rx_r_"))
    expect_identical(.ret$rx_pred_, c(1, 2))
    expect_identical(.ret$rx__sens_rx_pred__BY_ETA_1___, c(0.1, 0.2))
    # a plain solve is left alone
    expect_identical(.foceiLlikFrame(.ret), .ret)
  })

  test_that("the tables of a t endpoint do not build the plain inner and EBE models", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(maxOuterIterations = 0L, print = 0L, covMethod = "")
    ))
    .raw <- unclass(.fit$foceiModel)
    expect_s3_class(.raw$innerLlik, "rxode2")
    expect_s3_class(.raw$predOnlyLlik, "rxode2")
    expect_null(.raw$inner)
    expect_null(.raw$predOnly)
    expect_true(all(c("PRED", "IPRED", "CWRES", "IWRES") %in% names(.fit)))
    # asked for, the plain models are built, and give the table's numbers
    .i <- .fit$foceiModel$inner
    expect_s3_class(.i, "rxode2")
    .tp <- .fit$foceiThetaEtaParameters
    .a <- .foceiSolvePars(.fit, .i, .tp$ipred, returnType = "data.frame.TBS", what = "ipred")
    .b <- .foceiSolvePars(.fit, .raw$innerLlik, .tp$ipred, returnType = "data.frame.TBS", what = "ipred", llik = TRUE)
    expect_identical(.a$rx_pred_, .b$rx_pred_)
    expect_identical(.a$rx_r_, .b$rx_r_)
    expect_identical(.a$rx__sens_rx_pred__BY_ETA_1___, .b$rx__sens_rx_pred__BY_ETA_1___)
  })
})
