test_that("the singular inner Hessian warning of the final objective stays when a covariance is computed", {
  skip_on_cran()
  # an IV dose with a lag beside an oral one, one inner iteration: indefinite inner Hessians
  .mod <- function() {
    ini({
      tcl <- 0.5
      tv <- 2
      tka <- 0
      tlag <- -0.8
      add.sd <- 0.2
      eta.cl ~ 0.1
      eta.v ~ 0.1
      eta.lag ~ 0.05
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      ka <- exp(tka)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      alag(central) <- exp(tlag + eta.lag)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  eta0 <- rbind(
    c(-0.24, -0.17, 0.03),
    c(0, -0.16, 0.12),
    c(0.15, -0.67, 0.02),
    c(-0.09, -0.62, -0.26),
    c(0.13, -0.39, -0.29)
  )
  obs <- c(1, 1.6, 2, 4, 7, 9, 10, 12.5, 15, 20)

  cpf <- function(eta) {
    # closed form: 100 IV at 0, 100 oral at 8 (`iv` first) with the lag on the IV dose
    .k <- exp(0.5 + eta[1] - 2 - eta[2])
    .v <- exp(2 + eta[2])
    .t1 <- obs - exp(-0.8 + eta[3])
    .t2 <- pmax(obs - 8, 0)
    100 / .v * (ifelse(.t1 > 0, exp(-.k * .t1), 0) + (exp(-.k * .t2) - exp(-.t2)) / (1 - .k))
  }

  d <- do.call(
    rbind,
    lapply(seq_len(nrow(eta0)), function(i) {
      .o <- data.frame(ID = i, TIME = obs, AMT = 0, EVID = 0, CMT = "central")
      .o$DV <- cpf(eta0[i, ]) + 0.2 * c(1, -1, 0.5, -0.5, 1, -1, 0.5, 1, -1, 0.5)
      .d <- data.frame(ID = i, TIME = c(0, 8), AMT = 100, EVID = 1, CMT = c("central", "depot"), DV = NA)
      .r <- rbind(.d, .o)
      .r[order(.r$TIME, -.r$EVID), ]
    })
  )

  for (.cm in c("", "r", "s", "r,s")) {
    f <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      d,
      "laplace",
      laplaceControl(
        print = 0L,
        fast = FALSE,
        innerOpt = "n1qn1",
        maxInnerIterations = 1L,
        maxOuterIterations = 0L,
        covMethod = .cm,
        calcTables = FALSE,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
      )
    )))
    expect_true(any(grepl("singular inner Hessian", f$runInfo, fixed = TRUE)), info = .cm)
  }
})
