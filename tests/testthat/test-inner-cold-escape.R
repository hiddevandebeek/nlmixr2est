# The objective at a theta must not depend on whether it is the first call there.  A subject whose solve from
# eta = 0 ends in a poor local mode (here: a modeled lag next to an early observation, eta.cl and eta.f trading
# off) used to keep that mode on the first call and leave it only at the next call's warm-start reset check, so
# the first call's objective was 27 units above every later one at the same theta.  The solve's own result now
# gets the same reset check (innerEscape).
nmTest({
  test_that("Laplace objective: first and later calls at one theta agree (cold-start local mode)", {
    skip_on_cran()
    mod <- function() {
      ini({
        tka <- 0.3; tcl <- -1; tv <- 2.5; tlag <- -1; tf <- 0.5
        eta.cl ~ 0.15; eta.v ~ 0.08; eta.lag ~ 0.1; eta.f ~ 0.1
        add.sd <- 0.2; prop.sd <- 0.1
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag + eta.lag)
        f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        llsd <- sqrt(add.sd^2 + (prop.sd * cp)^2)
        ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
      })
    }
    d <- data.frame(
      ID = 1L, TIME = c(0, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24), AMT = c(100, rep(0, 11)),
      EVID = c(1L, rep(0L, 11)), CMT = c("depot", rep("center", 11)),
      DV = c(0, 0.0367977452301268, 1.31970351262708, 2.02033896819455, 2.88209577900306, 2.97842665816789,
             2.49046832831534, 2.2234513376686, 2.81307763968531, 2.27046108285539, 2.11583931120568,
             1.45507639087342)
    )
    st <- new.env()
    hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      st$f <- c(fn(par), fn(par), fn(par))
      list(x = par, convergence = 0L, message = "three calls at one point")
    }
    ctl <- laplaceControl(print = 0L, calcTables = FALSE, covMethod = "", outerOpt = hook, fast = TRUE,
                          rxControl = rxode2::rxControl(method = "liblsoda"))
    suppressMessages(suppressWarnings(nlmixr2(mod, d, "laplace", ctl)))
    expect_equal(st$f[1], st$f[2], tolerance = 1e-8)
    expect_equal(st$f[2], st$f[3], tolerance = 1e-8)
  })
})
