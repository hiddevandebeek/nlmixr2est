# The outer Hessian's third derivatives are differences along each eta.  The second derivatives jump
# where an observation meets the stop of an infusion whose duration has an eta, so a step across the
# stop must not enter the difference.
movingStopModel <- function() {
  ini({
    tcl <- log(2)
    tv <- log(10)
    tdur <- log(2)
    add.sd <- 0.5
    eta.cl ~ 0.1
    eta.dur ~ 0.1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    dur(central) <- exp(tdur + eta.dur)
    cp <- central / v
    cp ~ add(add.sd)
  })
}

# The outer Hessians at two steps with eta = 0 kept, so every infusion stops 2 h after its start;
# `near` is the observation next to the stop.
movingStopHessians <- function(near, doses = 0, steps = c(1e-3, 1e-5)) {
  nd <- length(doses)
  data <- data.frame(
    ID = 1L,
    TIME = c(doses, 1, near, 3, 6, 10),
    DV = c(rep(NA, nd), 4.2, 8.9, 6.1, 4.1, 1.2),
    AMT = c(rep(100 / nd, nd), rep(0, 5)),
    RATE = c(rep(-2, nd), rep(0, 5)),
    EVID = c(rep(1L, nd), rep(0L, 5))
  )
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    out <<- lapply(steps, function(h) tryCatch(control$hessian(par, relStep = h), error = conditionMessage))
    list(x = par, convergence = 0L, message = "probe")
  }
  withr::with_options(
    list(nlmixr2est.outerHessianSweep = FALSE),
    .nlmixr(
      movingStopModel,
      data,
      "focei",
      control = foceiControl(
        fast = TRUE,
        outerOpt = probe,
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        etaMat = matrix(0, 1, 2),
        maxInnerIterations = 0L,
        etaPolish = "none",
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
      )
    )
  )
  out
}

test_that("an observation within a difference step of an estimated infusion stop keeps the outer Hessian", {
  skip_on_cran()
  # the step 1e-3 moves the stop by 2e-3, the step 1e-5 by 2e-5
  for (near in c(1.9995, 2.0005, 1.9985, 2.0015, 1.9)) {
    h <- movingStopHessians(near)
    expect_equal(h[[1]], h[[2]], tolerance = 1e-4, info = paste("observation at", near))
  }
})

test_that("every element takes the same side when the observation is almost at the stop", {
  skip_on_cran()
  # the Hessian is continuous up to the stop on the observation's own side
  for (sgn in c(-1, 1)) {
    at <- movingStopHessians(2 + sgn * 1e-7, steps = 1e-3)[[1]]
    by <- movingStopHessians(2 + sgn * 1e-4, steps = 1e-5)[[1]]
    expect_equal(at, by, tolerance = 1e-3, info = paste("side", sgn))
  }
})

test_that("an observation between two moving stops takes a smaller step or says why not", {
  skip_on_cran()
  h <- movingStopHessians(2.0003, doses = c(0, 6e-4))
  expect_equal(h[[1]], h[[2]], tolerance = 1e-4)
  h <- movingStopHessians(2.0005, doses = c(0, 2e-3))
  expect_equal(h[[1]], h[[2]], tolerance = 1e-4)
  h <- movingStopHessians(2.000001, doses = c(0, 2e-6), steps = 1e-3)
  expect_match(h[[1]], "between two event times")
})

# DV is such that eta = 0 is the inner optimum, with a residual at the observation next to the stop
movingStopGradient <- function(model, near, dv, ..., data = NULL, analytic = TRUE, looser = FALSE) {
  data <- data %||%
    data.frame(
      ID = 1L,
      TIME = c(0, 0.7, 1.4, near, 2.6, 4, 7, 11),
      DV = c(NA, dv),
      AMT = c(100, rep(0, 7)),
      RATE = c(-2, rep(0, 7)),
      EVID = c(1L, rep(0L, 7))
    )
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    analytic <- as.numeric(gr(par))
    h <- if (looser) 1e-3 else 5e-6
    difference <- vapply(
      seq_along(par),
      function(j) {
        at <- function(s) {
          x <- par
          x[j] <- x[j] + s
          fn(x)
        }
        (at(h) - at(-h)) / (2 * h)
      },
      numeric(1)
    )
    out <<- list(analytic = analytic, difference = difference)
    list(x = par, convergence = 0L, message = "probe")
  }
  tight <- list(
    maxInnerIterations = 2000L,
    epsilon = 1e-11,
    sigdig = 8,
    etaPolish = "none",
    rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12)
  )
  args <- list(fast = TRUE, outerOpt = probe, print = 0, covMethod = "", calcTables = FALSE, ...)
  warned <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(nlmixr(model, data, "focei", control = do.call(foceiControl, c(args, if (!looser) tight)))),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      tryInvokeRestart("muffleWarning")
    }
  )
  # a fit keeps some of its warnings in runInfo
  out$warned <- c(warned, fit$runInfo)
  if (analytic) {
    expect_gt(fit$env$nAnalyticGradDirect, 0)
  }
  out
}

movingStopLl <- function() {
  ini({
    tcl <- log(2)
    tv <- log(10)
    tdur <- log(2)
    add.sd <- 0.5
    eta.cl ~ 0.1
    eta.dur ~ 0.1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    dur(central) <- exp(tdur + eta.dur)
    cp <- central / v
    ll(cp) ~ -log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
  })
}

movingStopData <- list(
  list(
    near = 1.9999,
    dv = c(3.2172518309, 6.4778464032, 7.9903378780, 7.2296955295, 5.7173191856, 2.9517396267, 1.3398688977)
  ),
  list(
    near = 2.00003,
    dv = c(3.0315541750, 6.1324951896, 7.7086322723, 7.3288891188, 5.7992315239, 3.0048597249, 1.3686293827)
  )
)

test_that("the gradient with detHessian = 'conditional' is right next to an estimated infusion stop", {
  skip_on_cran()
  for (d in movingStopData) {
    g <- movingStopGradient(movingStopModel, d$near, d$dv, detHessian = "conditional")
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d$near))
  }
})

test_that("the gradient of an ll() model is right next to an estimated infusion stop", {
  skip_on_cran()
  for (d in movingStopData) {
    g <- movingStopGradient(movingStopLl, d$near, d$dv)
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d$near))
  }
})

# Equal infusions at `starts`, 2 h long at eta = 0, observed at `t`: DV is such that eta = 0 is the inner optimum
movingStopTwo <- function(t, starts, amt) {
  cp <- function(e) {
    cl <- 2 * exp(e[1])
    dur <- 2 * exp(e[2])
    one <- function(s) {
      a <- 1 - exp(-cl / 10 * pmin(pmax(s, 0), dur))
      amt / dur / cl * a * exp(-cl / 10 * pmax(s - dur, 0))
    }
    rowSums(vapply(starts, function(s) one(t - s), numeric(length(t))))
  }
  h <- 1e-7
  j <- cbind(cp(c(h, 0)) - cp(c(-h, 0)), cp(c(0, h)) - cp(c(0, -h))) / (2 * h)
  .testSeed(3)
  e <- 0.3 * rnorm(length(t))
  dv <- cp(c(0, 0)) + e - j %*% solve(crossprod(j), crossprod(j, e))
  n <- length(starts)
  data <- data.frame(
    ID = 1L,
    TIME = c(starts, t),
    DV = c(rep(NA, n), dv),
    AMT = c(rep(amt, n), 0 * t),
    RATE = c(rep(-2, n), 0 * t),
    EVID = c(rep(1L, n), 0L * seq_along(t))
  )
  data[order(data$TIME, -data$EVID), ]
}

test_that("a gradient sees equal jumps on both sides of an observation", {
  skip_on_cran()
  # in the middle, and with one stop inside and one outside half the step
  for (d in list(c(2.0003, 6e-4), c(2.0005, 2e-3))) {
    data <- movingStopTwo(c(0.5, 1, 1.5, d[1], 3, 4, 6, 8, 11), c(0, d[2]), 50)
    g <- movingStopGradient(movingStopModel, detHessian = "conditional", data = data)
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d[1]))
  }
})

test_that("an ll() gradient between two moving stops is by differences and names the subject", {
  skip_on_cran()
  # two of many observations: each jump is small in the subject's summed block
  t <- sort(c(seq(0.2, 1.9, 0.1), seq(2.1, 11.9, 0.1), seq(12.2, 13.9, 0.1), seq(14.1, 23, 0.1), 2 - 3e-5, 14 + 3e-5))
  data <- movingStopTwo(t, c(0, 12), 100)
  g <- movingStopGradient(movingStopLl, data = data, analytic = FALSE, looser = TRUE)
  expect_match(g$warned, "observation of subject 1 lies between", all = FALSE)
  # -86.7 with both observations farther from the stops, -964 with the jumps in the difference
  expect_equal(g$analytic[2], -86.7, tolerance = 0.05)
  # the other two were 0.011 and 0.008, or 3 and 452, by the step search
  expect_equal(g$analytic[c(1, 3)], c(-0.0029, -0.0059), tolerance = 0.1)
  # one stop inside and one outside half the step
  data <- movingStopTwo(c(0.5, 1, 1.5, 2.0001, 3, 4, 6, 8, 11), c(0, 4e-4), 50)
  g <- movingStopGradient(movingStopLl, data = data, analytic = FALSE)
  expect_match(g$warned, "observation of subject 1 lies between", all = FALSE)
  expect_equal(g$analytic[1:3], g$difference[1:3], tolerance = 0.01)
})

test_that("the analytic covariance sees an observation between two moving stops", {
  skip_on_cran()
  fit <- function(gap, amt, ...) {
    data <- do.call(
      rbind,
      lapply(1:3, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, gap, 1, if (i == 1) 2 + gap / 2 else 1.7, 3, 6, 10),
          DV = c(NA, NA, c(4.2, 8.9, 6.1, 4.1, 1.2) * c(1, 1.15, 0.9)[i]),
          AMT = c(amt, rep(0, 5)),
          RATE = c(-2, -2, rep(0, 5)),
          EVID = c(1L, 1L, rep(0L, 5))
        )
      })
    )
    .nlmixrMsg(
      movingStopModel,
      data,
      "focei",
      control = foceiControl(
        fast = FALSE,
        print = 0,
        covMethod = "analytic",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 0L,
        etaMat = matrix(0, 3, 2),
        etaPolish = "none",
        ...
      )
    )
  }
  se <- function(f) sqrt(diag(as.matrix(f$cov)))[1:4]
  near <- fit(6e-4, c(50, 50))$fit
  expect_match(near$covMethod, "analytic")
  # (the second standard error was 0.030 with the jumps in the difference)
  expect_equal(se(near)[2], se(fit(0.02, c(50, 50))$fit)[2], tolerance = 0.05)
  # with tight solves a step small enough for stops 2e-5 h apart serves
  tight <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
  small <- fit(2e-5, c(80, 20), sigdig = 8, rxControl = tight)$fit
  expect_match(small$covMethod, "analytic")
  expect_equal(se(small), se(fit(2e-3, c(80, 20), sigdig = 8, rxControl = tight)$fit), tolerance = 0.01)
  # too close for any step: no covariance (the differences of the objective cross
  # the same stops), said with the subject
  close <- fit(2e-6, c(80, 20))
  expect_match(close$msg, "subject 1: an observation lies between two event times", all = FALSE)
  expect_no_match(close$msg, "using the finite-difference")
  expect_identical(close$fit$covMethod, "failed")
  expect_null(close$fit$cov)
})

# two doses `gap` apart, the observation between their stops; the residuals are
# orthogonal to the derivatives, so both etas stay 0
movingStopBetweenData <- function(gap) {
  amt <- c(80, 20)
  start <- c(0, gap)
  t <- c(0.7, 1.4, 2 + gap / 2, 2.6, 4, 7, 11)
  cc <- function(e) {
    cl <- 2 * exp(e[1])
    dur <- 2 * exp(e[2])
    k <- cl / 10
    Reduce(
      `+`,
      lapply(1:2, function(j) {
        s <- pmax(t - start[j], 0)
        amt[j] / dur / cl * (1 - exp(-k * pmin(s, dur))) * exp(-k * pmax(s - dur, 0))
      })
    )
  }
  h <- 1e-8
  jac <- cbind((cc(c(h, 0)) - cc(c(-h, 0))) / (2 * h), (cc(c(0, h)) - cc(c(0, -h))) / (2 * h))
  res <- -c(0.3, -0.2, 1, 0.1, -0.3, 0.2, 0.1)
  res <- 0.6 * (res - jac %*% solve(crossprod(jac), crossprod(jac, res)))
  data <- data.frame(
    ID = 1L,
    TIME = c(start, t),
    DV = c(NA, NA, cc(c(0, 0)) + res),
    AMT = c(amt, 0 * t),
    RATE = c(-2, -2, 0 * t),
    EVID = c(1L, 1L, 0L * seq_along(t))
  )
  data[order(data$TIME, -data$EVID), ]
}

test_that("no covariance when the exact gradient's differences cross stops on both sides", {
  skip_on_cran()
  fit <- function(gap) {
    .nlmixrMsg(
      movingStopModel,
      movingStopBetweenData(gap),
      "focei",
      control = foceiControl(
        fast = TRUE,
        covMethod = "r",
        print = 0,
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 2000L,
        epsilon = 1e-11,
        sigdig = 8,
        etaPolish = "none",
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12)
      )
    )
  }
  expect_true(isTRUE(fit(2e-3)$fit$env$covRGrad))
  close <- fit(2e-7)
  expect_length(grep("subject 1: an observation lies between two event times", close$msg), 1L)
  expect_no_match(close$msg, "outside the exact gradient's scope")
  expect_identical(close$fit$covMethod, "failed")
  # (the differences of the objective gave standard errors 0.09, 0.03 and 0.005)
  expect_null(close$fit$cov)
  expect_true(all(is.na(close$fit$parFixedDf$SE)))
})

# every infusion stops 2 h after its start (eta = 0 kept); `near` is the observation next to the stop
movingStopCov <- function(near, ...) {
  data <- do.call(
    rbind,
    lapply(1:3, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, 1, if (i == 1) near else 1.7, 3, 6, 10),
        DV = c(NA, c(4.2, 8.9, 6.1, 4.1, 1.2) * c(1, 1.15, 0.9)[i]),
        AMT = c(100, rep(0, 5)),
        RATE = c(-2, rep(0, 5)),
        EVID = c(1L, rep(0L, 5))
      )
    })
  )
  .nlmixr(
    movingStopModel,
    data,
    "focei",
    control = foceiControl(
      print = 0,
      calcTables = FALSE,
      maxOuterIterations = 0L,
      maxInnerIterations = 0L,
      etaMat = matrix(0, 3, 2),
      etaPolish = "none",
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12),
      ...
    )
  )
}

test_that("the per-subject third-order differences use one side of a moving stop", {
  skip_on_cran()
  se <- function(near, batch) {
    withr::with_envvar(c(FOCEI_NO_FD3_BATCH = if (batch) "" else "1"), {
      f <- movingStopCov(near, fast = FALSE, covMethod = "analytic")
    })
    expect_match(f$covMethod, "analytic")
    sqrt(diag(as.matrix(f$cov)))[1:3]
  }
  for (near in c(1.99997, 2.00003)) {
    expect_equal(se(near, FALSE), se(near, TRUE), tolerance = 1e-4, info = paste("observation at", near))
  }
})

# one subject whose eta is exactly 0 at the estimates: the residuals are orthogonal to the derivatives
movingStopModeData <- function(near) {
  t <- c(0.7, 1.4, near, 2.6, 4, 7, 11)
  cc <- function(e) {
    cl <- 2 * exp(e[1])
    dur <- 2 * exp(e[2])
    k <- cl / 10
    100 / dur / cl * (1 - exp(-k * pmin(t, dur))) * exp(-k * pmax(t - dur, 0))
  }
  h <- 1e-6
  j1 <- (cc(c(h, 0)) - cc(c(-h, 0))) / (2 * h)
  # one-sided for eta.dur, on the observation's side of the stop
  s <- if (near > 2) -h / 10 else h / 10
  jac <- cbind(j1, (cc(c(0, s)) - cc(c(0, 0))) / s)
  res <- -c(0.3, -0.2, 1, 0.1, -0.3, 0.2, 0.1)
  res <- 0.6 * (res - jac %*% solve(crossprod(jac), crossprod(jac, res)))
  data.frame(
    ID = 1L,
    TIME = c(0, t),
    DV = c(NA, cc(c(0, 0)) + res),
    AMT = c(100, rep(0, 7)),
    RATE = c(-2, rep(0, 7)),
    EVID = c(1L, rep(0L, 7))
  )
}

test_that("the covariance by differences of the exact gradient uses one side of a moving stop", {
  skip_on_cran()
  fit <- function(near) {
    .nlmixr(
      movingStopModel,
      movingStopModeData(near),
      "focei",
      control = foceiControl(
        fast = TRUE,
        covMethod = "r",
        print = 0,
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 2000L,
        epsilon = 1e-11,
        sigdig = 8,
        etaPolish = "none",
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12)
      )
    )
  }
  # the covariance's steps move the stop by about 1e-4 h; the standard errors are continuous on each side
  for (sgn in c(-1, 1)) {
    at <- fit(2 + sgn * 3e-5)
    by <- fit(2 + sgn * 5e-4)
    expect_true(isTRUE(at$env$covRGrad), info = paste("side", sgn))
    expect_equal(
      sqrt(diag(as.matrix(at$cov)))[1:3],
      sqrt(diag(as.matrix(by$cov)))[1:3],
      tolerance = 0.01,
      info = paste("side", sgn)
    )
  }
})

test_that("the per-subject differences see equal stops on both sides of an observation", {
  skip_on_cran()
  # two lagged infusions 0.002 h apart, one observation of each subject between their stops
  mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(10)
      tlag <- log(0.3)
      add.sd <- 0.5
      eta.cl ~ 0.1
      eta.lag ~ 0.05
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      alag(central) <- exp(tlag + eta.lag)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  t <- list(
    c(0.710473, 1.369065, 1.436556, 2.599521, 4.069638, 7.275467, 10.894431),
    c(0.682428, 1.285993, 1.487975, 2.661202, 3.874542, 7.125278, 10.921921),
    c(0.675958, 1.32718, 1.403538, 2.603876, 4.051842, 6.947825, 11.363331)
  )
  dv <- list(
    c(3.54651, 7.72106, 8.78893, 7.52318, 5.95086, 3.49929, 2.23627),
    c(4.21506, 5.78838, 7.8013, 3.48044, 2.96628, 0.62871, 0.0505214),
    c(3.79567, 8.28015, 9.04673, 8.38755, 7.32378, 5.26795, 2.59882)
  )
  data <- do.call(
    rbind,
    lapply(1:3, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, 0.002, t[[i]]),
        DV = c(NA, NA, dv[[i]]),
        AMT = c(50, 50, 0 * t[[i]]),
        RATE = c(50, 50, 0 * t[[i]]),
        EVID = c(1L, 1L, 0L * seq_along(t[[i]]))
      )
    })
  )
  eta <- matrix(c(-0.1771809, 0.2044767, 0.8699956, -0.05131802, -0.528042, 0.08366604), 3, byrow = TRUE)
  cov <- function(batch) {
    withr::with_envvar(c(FOCEI_NO_FD3_BATCH = if (batch) "" else "1"), {
      f <- .nlmixr(
        mod,
        data,
        "focei",
        control = foceiControl(
          fast = FALSE,
          print = 0,
          covMethod = "analytic",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          maxInnerIterations = 2000L,
          epsilon = 1e-11,
          sigdig = 8,
          etaPolish = "none",
          etaMat = eta,
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
        )
      )
    })
    as.matrix(f$cov)
  }
  # (the per-subject route's third standard error was 0.128 against 0.033)
  expect_equal(cov(FALSE), cov(TRUE), tolerance = 1e-4)
})
