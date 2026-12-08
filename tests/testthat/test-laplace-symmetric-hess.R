nmTest({
  # the exact Laplace inner Hessian reads the eta x eta second-order rows with i <= j only, so
  # its model asks rxode2 for the symmetric layout (each unordered pair once)
  .nSens2 <- function(m) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(m))
    assign("control", foceiControl(fast = TRUE, sensPrune = FALSE), envir = ui)
    .s <- suppressMessages(rxUiGet.foceiHdEta2(list(ui)))
    list(
      states = sum(grepl("^d/dt\\(", .s$..sens2)),
      neta = .s$..maxEta,
      nst = length(rxode2::rxStateOde(.s))
    )
  }
  .mod <- function(dose = "") {
    force(dose)
    eval(parse(
      text = sprintf(
        "function() {
        ini({
          tka <- 0.4
          tcl <- 1
          tv <- 3.4
          add.sd <- 0.7
          eta.ka ~ 0.3
          eta.cl ~ 0.2
          eta.v ~ 0.1
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          %s
          cp <- center / v
          cp ~ add(add.sd)
        })
      }",
        dose
      )
    ))
  }

  test_that("the Laplace inner Hessian model stores each eta pair once", {
    skip_on_cran()
    .r <- .nSens2(.mod())
    expect_equal(.r$states, .r$nst * .r$neta * (.r$neta + 1L) / 2L)
  })

  test_that("a modeled dose parameter keeps the full ordered pair grid", {
    skip_on_cran()
    for (.d in c("dur(center) <- exp(0.5 + eta.v)", "f(depot) <- 1 / (1 + exp(-eta.cl))")) {
      .r <- .nSens2(.mod(.d))
      expect_equal(.r$states, .r$nst * .r$neta^2L)
    }
  })

  test_that("the symmetric layout leaves the Laplace objective unchanged", {
    skip_on_cran()
    .testSeed(42)
    .tt <- c(0.5, 1, 2, 4, 8, 12)
    .d <- do.call(
      rbind,
      lapply(1:10, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 100, EVID = 1L, CMT = "depot", DV = NA_real_),
          data.frame(
            ID = i,
            TIME = .tt,
            AMT = 0,
            EVID = 0L,
            CMT = "center",
            DV = 3 * exp(-0.2 * .tt) + rnorm(length(.tt), 0, 0.3)
          )
        )
      })
    )
    .ctl <- laplaceControl(print = 0L, calcTables = FALSE, covMethod = "", maxOuterIterations = 0L, fast = TRUE)
    .fit <- function() .nlmixr(.mod(), .d, "laplace", .ctl)$objf
    .sym <- .fit()
    testthat::local_mocked_bindings(
      .nmRxSens = function(s, ..., prune = isTRUE(s$..nmSensPrune), symmetric = FALSE) {
        rxode2::.rxSens(s, ..., prune = prune)
      },
      .package = "nlmixr2est"
    )
    expect_equal(.fit(), .sym, tolerance = 1e-8)
  })
})
