nmTest({
  # The Laplace adjoint gradient does not solve forward again: the objective's last solve of a subject is the one of its
  # inner Hessian, (x, dx/deta, d2x/deta2) at the final etas, and that solve's record contracted with the weights
  # W = H^-1 / 2 is the forward record of the gradient's model (x, dx/deta, sigma = sum W d2x/deta2).
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if(!isTRUE(.rxode2Optional()[["adjKeepCtl"]]), "this rxode2 has no kept forward record")
  }
  .theo <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.2
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # saturable elimination, so that d2x/deta2 is driven by the second derivatives of the equations, and a parameter
  # without an eta
  .mm <- function() {
    ini({
      tka <- 0.45
      tvm <- 3
      tkm <- 1.5
      tv <- 3.45
      eta.vm ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      vm <- exp(tvm + eta.vm)
      km <- exp(tkm)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - vm * center / v / (km + center / v)
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .data <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    # (no observation of zero under a proportional error)
    .d[.d$EVID == 1L | .d$TIME > 0, ]
  }
  # objective and gradient after an objective at the same point, after one at another point, and twice at one point
  .grads <- function(mod, keep, cores = 1L) {
    withr::local_options(list(nlmixr2est.adjKeepLast = keep))
    .g <- list()
    .opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .x <- par + 0.02 * rep_len(c(1, -1), length(par))
      .add <- function(v) .g[[length(.g) + 1L]] <<- v
      .add(fn(par))
      .add(gr(par))
      .add(fn(.x))
      .add(gr(.x))
      .add(gr(.x))
      fn(par)
      .add(gr(.x))
      list(x = par, convergence = 0L, message = "")
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      .data(),
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        etaPolish = "none",
        outerOpt = .opt,
        sigdig = 8,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-11, rtol = 1e-11, cores = cores)
      )
    )))
    list(g = .g, keep = unlist(.f$env$nAdjKeep), seeded = unlist(.f$env$nAdjSeeded))
  }
  test_that("the Laplace gradient from the kept solve of the inner Hessian is the solved-again one", {
    .skipAdj()
    for (.m in list(.theo, .mm)) {
      .off <- .grads(.m, FALSE)
      expect_gt(.off$seeded[1], 0)
      expect_equal(.off$keep[3], 0)
      for (.c in c(1L, 4L)) {
        .on <- .grads(.m, TRUE, .c)
        expect_equal(.on$seeded, .off$seeded)
        # every subject of the two gradients that follow an objective at their point; a repeated gradient finds its
        # record spent and solves again
        expect_equal(.on$keep[3], 2 * 12)
        # (the kept solve and the gradient's own take different steps: equal to the solver's tolerance)
        expect_equal(.on$g, .off$g, tolerance = 1e-6)
      }
    }
  })
})
