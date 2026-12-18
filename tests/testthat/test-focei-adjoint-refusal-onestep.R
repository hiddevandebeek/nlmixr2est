nmTest({
  # A solve that runs out of steps (rxControl(maxsteps = <near the step count>)) on the one-step solvers, which have no
  # reversal check: a subject whose solve dies is counted, named in the one message and differenced at the fit's own
  # tolerance; a subject that cannot be differenced either (or too many refused subjects) restarts the fit on the forward
  # gradient, loudly, once.  So at every maxsteps the gradient is the right one (the forward gradient at ample steps) or the
  # fit said so: never a wrong gradient without the message.  The range is taken from the step count of the plain solve of
  # this data with that solver, so nothing here fixes a maxsteps at which something must happen.
  .skipM <- function(method) {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if(is.na(.foceiAdjointEngine(method)), paste0("this rxode2 has no adjoint engine for ", method))
  }
  .mod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  # two subjects get a last observation far out (500): their solve needs many more steps than the other ten
  .d0 <- nlmixr2data::theo_sd
  .d <- rbind(
    .d0,
    data.frame(
      ID = c(1L, 2L),
      TIME = 500,
      DV = 0,
      AMT = 0,
      EVID = 0L,
      CMT = 2L,
      WT = unlist(lapply(c(1L, 2L), function(.i) .d0$WT[.d0$ID == .i][1])),
      stringsAsFactors = FALSE
    )[, names(.d0)]
  )
  .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  # the gradient and the counters at the starting estimates
  .one <- function(method, adj, maxsteps, tol = 1e-9, fd = FALSE) {
    .st <- new.env()
    .msg <- character(0)
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$f <- fn(par)
      .st$g <- as.numeric(gr(par))
      # (the central difference of the objective itself, as this run solves it)
      if (fd) {
        .st$fd <- vapply(seq_along(par), function(.i) {
          .h <- 1e-5 * max(1, abs(par[.i]))
          .p <- par
          .q <- par
          .p[.i] <- par[.i] + .h
          .q[.i] <- par[.i] - .h
          (fn(.p) - fn(.q)) / (2 * .h)
        }, 0)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .ctl <- foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = .hook,
      sigdig = 3,
      etaPolish = "none",
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = tol, rtol = tol, cores = 1L, maxsteps = maxsteps)
    )
    .f <- try(
      withCallingHandlers(
        suppressWarnings(nlmixr2(.mod, .d, "focei", .ctl)),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      ),
      silent = TRUE
    )
    # a fit that stops with an error is announced (too few steps for any subject at the starting estimates)
    if (inherits(.f, "try-error")) {
      return(list(error = as.character(.f), msg = .msg))
    }
    list(g = .st$g, fd = .st$fd, env = .f$env, msg = .msg)
  }
  # the smallest maxsteps at which the plain solve of this data at the starting estimates completes
  .stepsNeeded <- function(method, dat, tol = 1e-9) {
    .m <- rxode2::rxode2("
      ka <- 1.5; cl <- 2.7; v <- 31.5
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
    ")
    .ok <- function(ms) {
      .s <- try(
        suppressWarnings(suppressMessages(
          rxode2::rxSolve(
            .m,
            dat[, c("ID", "TIME", "AMT", "EVID", "CMT")],
            atol = tol,
            rtol = tol,
            maxsteps = ms,
            method = method,
            cores = 1L,
            returnType = "data.frame"
          )
        )),
        silent = TRUE
      )
      !inherits(.s, "try-error") && all(is.finite(.s$cp))
    }
    .lo <- 1L
    .hi <- 20000L
    while (.hi - .lo > 1L) {
      .mid <- (.lo + .hi) %/% 2L
      if (.ok(.mid)) .hi <- .mid else .lo <- .mid
    }
    .hi
  }
  # one maxsteps: the properties; returns what happened
  .check <- function(method, ms, ref) {
    .a <- .one(method, TRUE, ms)
    if (!is.null(.a$error)) {
      expect_match(.a$error, "ODE solve failed for every subject", info = paste0(method, ", maxsteps ", ms))
      return(list(again = 0L, failed = 0L, err = NA_real_, stopped = TRUE, info = ""))
    }
    .again <- sum(grepl("the fit starts again", .a$msg))
    # a subject the objective itself replaces by the penalty constant (its own solve died) has no gradient on any route: the
    # fit says so (the penalty warning) and the adjoint gradient is the forward gradient of the same objective.  ros4: the
    # forward route's augmented solve does not die where the objective's does (at maxsteps 100 it has no penalised subject,
    # nPenalSubjGrad 0 against 1, and its gradient keeps that subject's term: 5e-2 apart, while the adjoint gradient matches
    # the difference of the penalised objective to 3e-6): the reference is the difference of the objective itself.  (dop853's
    # penalised objective jumps where a perturbed subject dies: no difference there, the forward gradient agrees to 2e-10.)
    .pen <- !is.null(.a$env$nPenalSubjGrad) && .a$env$nPenalSubjGrad > 0L && .again == 0L
    if (.pen) {
      expect_true(any(grepl("badSolveObjfAdj", .a$env$runInfo)), info = paste0(method, ", maxsteps ", ms))
      ref <- if (method == "ros4") list(g = .one(method, TRUE, ms, fd = TRUE)$fd) else .one(method, FALSE, ms)
    }
    .fin <- all(is.finite(.a$g))
    .err <- if (.fin) max(abs(.a$g - ref$g)) / max(abs(ref$g)) else Inf
    .n <- .a$env$nAdjCheck
    .chk <- .a$msg[grepl("reversal check ran on", .a$msg)]
    .named <- if (length(.chk)) {
      .x <- regmatches(.chk, regexec("\\(subject\\(s\\) no\\. ([0-9, ]+)\\)", .chk))[[1]]
      if (length(.x) > 1L) as.integer(strsplit(.x[2], ", ")[[1]]) else integer(0)
    } else {
      integer(0)
    }
    .failed <- if (is.null(.n)) 0L else .n[["failed"]]
    .info <- paste0(
      method, ", maxsteps ", ms, ": error ", signif(.err, 3), ", restart messages ", .again, ", failed subjects ",
      .failed, ", named ", length(.named)
    )
    expect_lte(.again, 1L, label = .info)
    expect_true(.fin, info = .info)
    if (.again == 0L) {
      # never a wrong gradient without the message: right, or the dead subjects were counted and named
      if (.failed == 0L) {
        expect_lt(.err, 2e-2, label = .info)
      } else {
        expect_length(.chk, 1L)
        expect_gt(length(.named), 0L, label = .info)
        expect_gte(.failed, length(.named), label = .info)
        expect_gt(.a$env$nOuterFdInd, 0L, label = .info)
        # (the differenced subjects solve at the fit's own tolerance: the gradient is still the right one)
        expect_lt(.err, 2e-2, label = .info)
      }
    } else {
      # the restart is announced once and gives a gradient (the forward gradient at a maxsteps this small is itself rough)
      expect_equal(.again, 1L, info = .info)
    }
    list(again = .again, failed = .failed, err = .err, info = .info, pen = .pen)
  }

  for (.method in c("dop853", "ros4")) {
    local({
      .method <- .method
      test_that(paste0(
        .method,
        ": a solve that runs out of steps gives the right gradient or an announced one; every dead subject is counted and named"
      ), {
        .skipM(.method)
        # (the re-solve of the gradient is what runs out of steps here: no kept record of the objective's solve)
        withr::local_options(nlmixr2est.adjKeepLast = FALSE)
        .ref <- .one(.method, FALSE, 50000L)
        # the step counts of the plain solve: the ten short subjects, then all twelve
        .m0 <- .stepsNeeded(.method, .d[.d$ID > 2L, ])
        .m1 <- .stepsNeeded(.method, .d)
        expect_gt(.m1, 2L * .m0)
        expect_lt(.m1, 20000L)
        # from a little below the short subjects' count to the long subjects' (the two long subjects die first), every
        # value visited is checked
        .ms <- c(.m0 - 1L, .m0, round(.m0 + (.m1 - .m0) * c(0.05, 0.3, 0.6, 0.9)), .m1 - 1L, .m1, .m1 + 8L)
        # ros4 counts maxsteps per solved interval, in the gradient's own re-solve as in the objective's: no maxsteps lets the
        # re-solve die alone, so the dead subjects are the objective's own (penalty constant): values well below the count too
        if (.method == "ros4") .ms <- c(round(.m0 * c(0.3, 0.5, 0.7)), .ms)
        .ms <- unique(as.integer(.ms))
        .got <- lapply(.ms, function(.k) .check(.method, .k, .ref))
        .res <- do.call(rbind, lapply(.got, function(.x) data.frame(again = .x$again, failed = .x$failed, stopped = isTRUE(.x$stopped), pen = isTRUE(.x$pen))))
        # the range reaches fits that keep the adjoint gradient
        expect_true(any(.res$again == 0L & !.res$stopped), info = "some maxsteps keeps the adjoint gradient")
        # the long subjects die before the short ones: some maxsteps has dead subjects, counted and named, or a restart said so
        # (ros4: a subject that dies in the gradient's re-solve died in the objective too: it is replaced by the penalty
        # constant, which the fit counts and announces)
        expect_true(any(.res$failed > 0L | .res$again > 0L | .res$pen), info = paste0("some maxsteps kills a subject with ", .method))
        # ros4: the two long subjects die in the objective's solve; each is counted as a penalised subject, the other ten
        # keep the adjoint gradient
        if (.method == "ros4") expect_true(any(.res$pen & .res$again == 0L), info = "ros4: dead subjects penalised and counted")
      })
    })
  }
})
