# The sweep Hessian reverses the recorded steps of the fit's own solver: every solver of rxode2's adjoint map is
# served, and its Hessian equals the finite-difference-of-gradient route (a rational Michaelis-Menten flux, one eta)
nmTest({
  test_that("the sweep Hessian of each solver equals the grid route", {
    skip_on_cran()
    skip_if(is.null(.nmRxFun(".rxAdjointMethodMap")), "this rxode2 has no adjoint map")
    .mod <- function() {
      ini({
        tvm <- 2.3
        tv <- 2.3
        eta.vm ~ 0.1
        add.sd <- 0.5
      })
      model({
        vm <- exp(tvm + eta.vm)
        v <- exp(tv)
        d / dt(A) <- -vm * A / (20 + A)
        cp <- A / v
        cp ~ add(add.sd)
      })
    }
    set.seed(1)
    .d <- do.call(rbind, lapply(1:8, function(i) {
      .e <- as.data.frame(rxode2::et(amt = 100, cmt = 1) |> rxode2::et(c(0.37, 1.3, 2.9, 5.1)))
      .e$id <- i
      .e$dv <- NA_real_
      .w <- .e$evid == 0
      .e$dv[.w] <- 10 * exp(-0.1 * .e$time[.w]) * (1 + rnorm(sum(.w), 0, 0.1))
      .e$cmt <- ifelse(.e$evid == 1, 1, NA)
      .e[, c("id", "time", "amt", "evid", "cmt", "dv")]
    }))
    .hess <- function(.sweep, .method) {
      .G <- new.env()
      .G$H <- list()
      .o <- get(".trustOuterCurvature", asNamespace("nlmixr2est"))
      .un <- getFromNamespace("assignInNamespace", "utils")
      .un(
        ".trustOuterCurvature",
        function(control, ...) {
          .f <- control$hessian
          control$hessian <- function(...) {
            .r <- .f(...)
            .G$H[[length(.G$H) + 1L]] <- .r
            .r
          }
          .o(control, ...)
        },
        "nlmixr2est"
      )
      on.exit(.un(".trustOuterCurvature", .o, "nlmixr2est"))
      withr::local_options(nlmixr2est.outerHessianSweep = .sweep)
      .rc <- rxode2::rxControl(method = .method, cores = 1L, atol = 1e-10, rtol = 1e-10)
      .ctl <- foceiControl(
        print = 0L, covMethod = "", calcTables = FALSE, rxControl = .rc, sigdig = 6L, fast = TRUE,
        adjointGrad = FALSE, outerOpt = "trust", outerTrustHessian = "analytic", maxOuterIterations = 1L
      )
      suppressWarnings(suppressMessages(nlmixr2(.mod, .d, est = "focei", control = .ctl)))
      .G$H[[length(.G$H)]]
    }
    for (.m in c("liblsoda", "dop853", "ros4", "radauiia5", "dop5", "rk4")) {
      .hs <- .hess(TRUE, .m)
      .hg <- .hess(FALSE, .m)
      expect_false(identical(.hs, .hg), info = .m)
      expect_equal(.hs, .hg, tolerance = 1e-6, info = .m)
    }
  })

  test_that("a solver without an adjoint partner keeps the grid Hessian", {
    skip_on_cran()
    skip_if(is.null(.nmRxFun(".rxAdjointMethodMap")), "this rxode2 has no adjoint map")
    expect_false("lsoda" %in% names(.foceiHessianSweepEngines()))
    expect_true(all(c("liblsoda", "dop853", "ros4", "radauiia5") %in% names(.foceiHessianSweepEngines())))
  })
})
