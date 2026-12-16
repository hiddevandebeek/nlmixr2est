nmTest({
  # A mixed linCmt() + ODE inner model: the eta sensitivities of the ODE state agree with central
  # finite differences.
  test_that("a mixed linCmt() + ODE inner model's eta sensitivities match finite differences", {
    skip_on_cran()
    mk <- function(lin) {
      f <- function() {
        ini({
          tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30)
          tkout <- log(0.2); tic50 <- log(1)
          eta.cl ~ 0.1; eta.v ~ 0.1; eta.kout ~ 0.1
          prop.sd <- 0.1; add.sd <- 0.1
        })
        model({
          ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          q <- exp(tq); vp <- exp(tvp)
          kout <- exp(tkout + eta.kout); ic50 <- exp(tic50)
          cp <- linCmt()
          kin <- kout * 10
          d/dt(R) <- kin * (1 - cp/(ic50 + cp)) - kout * R
          R(0) <- 10
          cp ~ prop(prop.sd)
          Reff <- R
          Reff ~ add(add.sd)
        })
      }
      if (lin) return(f)
      body(f)[[3]] <- quote(model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        q <- exp(tq); vp <- exp(tvp)
        kout <- exp(tkout + eta.kout); ic50 <- exp(tic50)
        d/dt(depot) <- -ka*depot
        d/dt(central) <- ka*depot - cl/v*central - q/v*central + q/vp*periph
        d/dt(periph) <- q/v*central - q/vp*periph
        cp <- central/v
        kin <- kout * 10
        d/dt(R) <- kin * (1 - cp/(ic50 + cp)) - kout * R
        R(0) <- 10
        cp ~ prop(prop.sd)
        Reff <- R
        Reff ~ add(add.sd)
      }))
      f
    }
    th <- c(log(1), log(3), log(20), log(2), log(30), log(.2), log(1), 0.1, 0.1)
    par <- function(e) c(setNames(th, paste0("THETA[", 1:9, "]")), setNames(e, paste0("ETA[", 1:3, "]")))
    tt <- c(0.5, 1, 2, 4, 6, 8, 12, 16, 24, 36, 48)
    ev <- rbind(data.frame(ID = 1, TIME = 0, EVID = 1, AMT = 100, CMT = "depot", DVID = NA),
                data.frame(ID = 1, TIME = tt, EVID = 0, AMT = 0, CMT = NA, DVID = 2))
    sol <- function(m, e) {
      as.data.frame(rxSolve(m, par(e), ev, atol = 1e-12, rtol = 1e-12, method = "liblsoda",
                            cores = 1, addDosing = FALSE))
    }
    e0 <- c(0.2, -0.1, 0.15); h <- 1e-5
    m <- rxode2::assertRxUi(mk(TRUE))$foceiModel$inner
    b <- sol(m, e0)
    for (k in 1:3) {
      ep <- e0; ep[k] <- ep[k] + h; em <- e0; em[k] <- em[k] - h
      fd <- (sol(m, ep)$R - sol(m, em)$R) / (2 * h)
      expect_equal(b[[paste0("rx__sens_R_BY_ETA_", k, "___")]], fd, tolerance = 1e-7)
    }
  })
})
