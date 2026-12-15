#' Is the trust-region outer Hessian formed by one backward sweep?
#'
#' Internal switch `options(nlmixr2est.outerHessianSweep)` (on unless `FALSE`): the third-order contractions (and
#' the theta-theta second-order ones) of the exact outer Hessian come from one seeded reverse sweep
#' of liblsoda's recorded steps with pair quadratures, over the minimal second-order model, instead of
#' finite differences of the full second-order model along every eta.  Needs an rxode2 with the
#' second-derivative block of the Jacobian companion.
#' @return logical
#' @noRd
.foceiHessianSweep <- function() {
  .foceiSweepOn() && .foceiSweepEngine()
}

#' Does the installed rxode2 have the engine of the sweep Hessian?
#' @return logical
#' @noRd
.foceiSweepEngine <- function() {
  all(.rxode2Optional()[c("adjSeedKSet", "adjPairSet", "adjJacSet", "adjJac2Set", "adjLayoutSwap")]) &&
    "jac" %in% names(formals(rxode2::.rxAdjointExpand))
}

#' Is the sweep Hessian asked for?
#'
#' On unless `options(nlmixr2est.outerHessianSweep = FALSE)`, and only when the installed rxode2 has the engine.
#' @return logical
#' @noRd
.foceiSweepOn <- function() {
  .o <- getOption("nlmixr2est.outerHessianSweep", NULL)
  if (is.null(.o)) .foceiSweepEngine() else isTRUE(.o)
}

#' Was the sweep Hessian asked for by the option itself (`TRUE`)?  Only then a decline is said.
#' @return logical
#' @noRd
.foceiSweepExplicit <- function() {
  isTRUE(getOption("nlmixr2est.outerHessianSweep", NULL))
}

#' Why a trust fit asked for the sweep Hessian keeps main's exact Hessian (finite-differenced third-order
#' sensitivities over the full second-order model), or `NULL` when the sweep serves it
#' @param ui model UI holding the fit's control
#' @return character(1) or `NULL`
#' @noRd
.foceiHessianSweepWhy <- function(ui) {
  .f <- rxode2::rxGetControl(ui, "hessianSweepFacts", NULL)
  .m <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())$method
  .t <- rxode2::odeMethodToInt(NULL)
  .n <- if (is.character(.m)) .m else names(.t)[match(.m, .t)]
  if (!identical(.n, "liblsoda")) {
    paste0("the '", .n, "' solver is not covered (liblsoda only)")
  } else if (.foceiUsesLinCmt(ui)) {
    paste0(
      "a linCmt() model is not covered (its compartments are closed-form: ",
      "the sweep reverses the recorded steps of an ODE solve)"
    )
  } else if (is.null(.f)) {
    "the data could not be read"
  } else if (isTRUE(.f$ss)) {
    if (isTRUE(.f$evPairs)) {
      "lagged steady-state doses in classic EVID form are not covered"
    } else {
      "steady-state doses are not covered"
    }
  } else if (isTRUE(.f$evBad) && !(isTRUE(.f$evPairs) && .foceiHessianSweepOffEvents())) {
    if (isTRUE(.f$evPairs)) {
      "compartment-off or EVID = 7 records are not covered"
    } else {
      "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
    }
  } else if (isTRUE(.f$evOff) && .foceiHessianSweepLagReadsDir(ui)) {
    # (the engine's pair rows are NA there: a lag that reads an eta at an off, on or phantom record)
    "compartment-off or EVID = 7 records with a lag time that reads an eta or an estimated parameter are not covered"
  } else {
    NULL
  }
}

#' Does a lag time (`alag()` / `lag()`) of the model read an eta or an estimated theta, through any chain of
#' assignments?  A model whose lag cannot be read counts as reading one.
#' @param ui model UI
#' @param fns the dosing modifiers to look at (`alag()` / `lag()` by default)
#' @return logical
#' @noRd
.foceiHessianSweepLagReadsDir <- function(ui, fns = c("alag", "lag")) {
  .ex <- tryCatch(ui$lstExpr, error = function(e) NULL)
  .df <- tryCatch(ui$iniDf, error = function(e) NULL)
  if (is.null(.ex) || is.null(.df)) {
    return(TRUE)
  }
  .dir <- .df$name[
    !is.na(.df$neta1) | (!is.na(.df$ntheta) & is.na(.df$err) & !.df$fix)
  ]
  .st <- new.env(parent = emptyenv()) # what the walk collects
  .st$reads <- list()
  .st$lag <- character(0)
  .walk <- function(.e, .ctx) {
    if (!is.call(.e)) {
      return(invisible())
    }
    .f <- as.character(.e[[1L]])[1L]
    if (.f %in% c("<-", "=") && length(.e) == 3L) {
      .l <- .e[[2L]]
      .v <- unique(c(.ctx, all.vars(.e[[3L]])))
      if (is.call(.l) && as.character(.l[[1L]])[1L] %in% fns) {
        .st$lag <- c(.st$lag, .v)
      } else if (is.name(.l)) {
        .st$reads[[as.character(.l)]] <- unique(c(.st$reads[[as.character(.l)]], .v))
      }
    } else if (.f == "if" && length(.e) >= 3L) {
      .c <- unique(c(.ctx, all.vars(.e[[2L]])))
      for (.i in 3:length(.e)) {
        .walk(.e[[.i]], .c)
      }
    } else if (.f == "{") {
      for (.i in seq_along(.e)[-1L]) {
        .walk(.e[[.i]], .ctx)
      }
    }
    invisible()
  }
  for (.e in .ex) {
    .walk(.e, character(0))
  }
  .seen <- character(0)
  .todo <- unique(.st$lag)
  while (length(.todo)) {
    .x <- .todo[1L]
    .todo <- .todo[-1L]
    if (!(.x %in% .seen)) {
      .seen <- c(.seen, .x)
      .todo <- c(.todo, .st$reads[[.x]])
    }
  }
  any(.seen %in% .dir)
}

#' Is the outer optimizer one the sweep Hessian serves: `"trust"`, or a function (`outerOpt = <function>`)
#' that reads `control$hessian`?
#' @param ui model UI holding the fit's control
#' @return logical
#' @noRd
.foceiHessianSweepOpt <- function(ui) {
  rxode2::rxGetControl(ui, "outerOptTxt", "") %in% c("trust", "custom")
}

#' Is the outer optimizer `"nlminb"` on the analytic gradient: its covariance step takes R from the sweep
#'
#' The optimizer itself keeps its BFGS approximation (`outerTrustHessian = "auto"`); only the covariance reads the
#' sweep model; a fit with no covariance step (`covMethod = ""`) never reads it, so it is not built.
#'
#' A FOCEi or ll() / est = "laplace" fit with nlminb builds the sweep model (a large compile) for the covariance
#' only when `options(nlmixr2est.outerHessianSweep = TRUE)` asks for it: its covariance takes R from central
#' differences of the exact adjoint gradient (`covGrad`), which needs no model beyond the fit's own and is
#' faster in total (set-up plus covariance).  A trust outer keeps the sweep.
#' @param ui model UI holding the fit's control
#' @return logical
#' @noRd
.foceiCovSweepOpt <- function(ui) {
  identical(rxode2::rxGetControl(ui, "outerOptTxt", ""), "nlminb") &&
    isTRUE(rxode2::rxGetControl(ui, "fast", FALSE)) &&
    !identical(as.integer(rxode2::rxGetControl(ui, "covMethod", 1L)), 0L) &&
    .foceiSweepExplicit()
}

#' Does the engine form the second-order event terms of this model's dosing modifiers for these doses?
#'
#' A dosing modifier that reads a direction has second-order event terms.  The engine forms them for
#' boluses when only bioavailabilities read one (`depBolus`), and for boluses and infusions when no modifier
#' reads a state and the equations do not read time (`depMove`): then not at steady state, but for a bolus
#' whose lag time reads no direction.  Never with multiply records (their factor is F amt) or ss = 2 doses.
#' @param h2 the second-derivative block of the Jacobian companion (`$jacComp$h2`)
#' @param doses what the data's doses are (`.foceiHessianSweepDoses()`), or `NA`
#' @return logical(1)
#' @noRd
.foceiHessianSweepBio <- function(h2, doses) {
  .fl <- if (is.na(doses)) NULL else strsplit(doses, "", fixed = TRUE)[[1]]
  isTRUE(h2$depBolus) &&
    !is.na(doses) &&
    !("m" %in% .fl) &&
    !("2" %in% .fl) &&
    if (isTRUE(h2$depMove)) {
      !("s" %in% .fl) || (!("i" %in% .fl) && !isTRUE(h2$depKinds[["lag"]]))
    } else {
      !("i" %in% .fl)
    }
}

#' The grid decision of a trust fit that may use the sweep Hessian
#'
#' Made once, at model-build time, from the option, the control and the data facts (the cache digest
#' records it).  `ask`: the sweep Hessian is on and applies to this kind of fit (FOCEI or FOCE,
#' `outerOpt = "trust"` with the analytic outer Hessian); `why`: the reason it cannot serve it, or
#' `NULL` when it can (the model-dependent reason, that the sweep model does not build, is added by
#' `rxUiGet.foceiOuter`).
#' @param ui model UI holding the fit's control
#' @param caller `.analyticGradCaller(ui)`
#' @param dirLL the ll() direction set, or `NULL`
#' @return list(ask, why)
#' @noRd
.foceiHessianSweepPlan <- function(ui, caller = .analyticGradCaller(ui), dirLL = NULL) {
  .ask <- .foceiSweepOn() &&
    ((.foceiHessianSweepOpt(ui) && .foceiOuterWantsHessian(ui, auto = TRUE)) || .foceiCovSweepOpt(ui)) &&
    identical(caller, "focei")
  # an ll() / est = "laplace" fit: the sweep runs over the contracted model of its own (`rxUiGet.foceiOuterSweep`),
  # with the Laplace adjoint's decline table (what that model and the engine cover)
  .ll <- .ask && (!is.null(dirLL) || .foceiLapAdjScope(ui))
  .why <- if (!.ask) {
    NULL
  } else if (!.foceiHessianSweep()) {
    "the installed rxode2 does not provide the sweep (pair quadratures)"
  } else if (.ll) {
    .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
    .foceiLapAdjDecline(list(ui = ui, dir = dirLL, facts = .facts), skip = c("trustHessian", "etaPolish"))
  } else if (!.foceiHessianSweep()) {
    "the installed rxode2 does not provide the sweep (pair quadratures)"
  } else if (
    as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L &&
      as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) == 0L
  ) {
    "AGQ without interaction is not covered"
  } else if (
    as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L &&
      (is.finite(rxode2::rxGetControl(ui, "agqLow", -Inf)) || is.finite(rxode2::rxGetControl(ui, "agqHi", Inf)))
  ) {
    "AGQ with a clamped grid (agqLow/agqHi) is not covered"
  } else if (identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")) {
    "the conditional determinant Hessian is not covered"
  } else {
    .foceiHessianSweepWhy(ui)
  }
  list(ask = .ask, why = .why)
}

#' Does the sweep Hessian serve this fit (asked for, and nothing in the plan declines it)?
#'
#' The model carries the sweep's companion only then: a fit the sweep does not cover (another solver, ...) must not
#' find one at the covariance step.
#' @param ui model UI holding the fit's control
#' @return logical(1)
#' @noRd
.foceiHessianSweepServes <- function(ui) {
  .p <- .foceiHessianSweepPlan(ui)
  .p$ask && is.null(.p$why)
}

#' Say once per fit that the sweep Hessian was asked for and main's route runs
#' @param ui model UI
#' @param why the reason
#' @param keep what the fit keeps instead
#' @noRd
.foceiHessianSweepSay <- function(
  ui,
  why,
  keep = "the exact Hessian from finite-differenced third-order sensitivities"
) {
  if (.foceiSweepExplicit() && !isTRUE(rxode2::rxGetControl(ui, "hessianSweepSaid", FALSE))) {
    rxode2::rxAssignControlValue(ui, "hessianSweepSaid", TRUE)
    .minfo(sprintf("outer Hessian sweep: %s; keeping %s", why, keep))
  }
  invisible(NULL)
}

#' The sweep's companion of an augmented (minimal) outer model
#'
#' The z part of the model (the states and their eta sensitivities, the leading states of the
#' solve) with the outputs f, R, df/deta, dR/deta: its Jacobian and the second derivatives over
#' (z, model directions, residual thetas), as rxode2's Jacobian companion.
#' @param modTxt augmented-model body
#' @param st base ODE states
#' @param mfDirs model directions with integrated state sensitivities
#' @param fDirs every prediction direction (covariate directions included)
#' @param covMap covariate directions (`.foceiAnalyticCovDirMap()`)
#' @param sigTh theta numbers of the residual parameters, in rsig column order
#' @param doses what the data's doses are (`.foceiHessianSweepDoses()`), which decides whether a dosing
#'   modifier that reads a direction is covered (rxode2's modifier rows of the companion): letters `m`
#'   (multiply records), `2` (ss = 2 doses), `s` (steady-state doses), `i` (infusions), or `NA` (not known)
#' @param extra further base states after z (the Laplace sweep's contracted states sigma)
#' @param outs the seeded outputs (`NULL`: f, R and their eta derivatives)
#' @param facts `rxGetControl(ui, "adjointDataFacts")` when the model text is to carry the dose jumps of the
#'   tangent states (`doseLines`), else `NULL`
#' @return list, or NULL when the sweep does not apply
#' @noRd
.foceiHessianSweepBody <- function(
  modTxt,
  st,
  mfDirs,
  fDirs,
  covMap,
  sigTh,
  doses = NA_character_,
  extra = character(0),
  outs = NULL,
  facts = NULL
) {
  .lines <- strsplit(.foceiUnbracket(modTxt), "\n", fixed = TRUE)[[1]]
  .eta <- mfDirs[startsWith(mfDirs, "ETA_")]
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .zn <- c(st, unlist(lapply(.eta, function(.e) .sens(st, .e))), extra)
  .ren <- stats::setNames(c(st, unlist(lapply(.eta, function(.e) paste0("rx_as_", st, "_", .e))), extra), .zn)
  .state <- function(.re) ifelse(grepl(.re, .lines), sub(.re, "\\1", .lines), "")
  .ode <- .state("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$")
  .ic <- .state("^\\s*([A-Za-z0-9_.]+)\\(0\\)\\s*=.*$")
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  # z: the states present (a pruned tangent has none), in the solve's order
  .zx <- c(rep(st, 1L + length(.eta)), extra)[.zn %in% .ode]
  .ze <- c(rep("", length(st)), rep(.eta, each = length(st)), rep("", length(extra)))[.zn %in% .ode]
  .zn <- .zn[.zn %in% .ode]
  .rev <- c(.lines[.ode %in% .zn], .lines[.isDose], .lines[.ic %in% .zn])
  .outRhs <- function(.nm) {
    .l <- grep(paste0("^\\s*", .nm, "\\s*="), .lines, value = TRUE)
    if (length(.l) == 0L) "0" else sub("^[^=]*=\\s*", "", .l[1])
  }
  .outs <- if (is.null(outs)) c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", .eta), paste0("rx_rvar1_", .eta)) else outs
  .outE <- vapply(.outs, .outRhs, character(1))
  .fix <- function(.t) {
    for (.o in names(.ren)[.ren != names(.ren)]) {
      .t <- gsub(.o, .ren[[.o]], .t, fixed = TRUE)
    }
    .t
  }
  .rev <- .fix(.rev)
  .outE <- .fix(.outE)
  # the z equations and the outputs must be closed over z
  if (any(grepl("rx__sens_", c(.rev, .outE), fixed = TRUE)) || any(grepl("rx_time_pk|delay\\(", .rev))) {
    return(NULL)
  }
  .hvp <- c(mfDirs, sprintf("THETA_%d_", sigTh))
  .in <- vapply(.hvp, function(.t) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .rev)), logical(1))
  if (any(!.in)) {
    .rev <- c(sprintf("param(%s)", paste(.hvp[!.in], collapse = ", ")), .rev)
  }
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev, collapse = "\n")),
    character(0),
    slots = FALSE,
    jac = FALSE,
    hvp = .hvp,
    outputs = .outE,
    hess = TRUE
  )
  .j <- .x$jacComp
  # a dosing modifier that reads a direction has second-order event terms the engine forms for some doses
  .bio <- .foceiHessianSweepBio(.j$h2, doses)
  if (is.null(.j$h2$nb) || (any(.j$h2$dep) && !.bio) || !identical(.x$st, unname(.ren[.zn]))) {
    return(NULL)
  }
  .jump <- if (!is.null(facts)) .foceiHessianSweepDoseJumps(.lines, .ode, st, mfDirs, facts)
  if (is.character(.jump)) {
    return(NULL)
  }
  .src <- match(fDirs, mfDirs)
  for (.d in which(is.na(.src))) {
    .src[.d] <- match(covMap[[fDirs[.d]]]$etaDir, mfDirs)
  }
  if (anyNA(.src)) {
    return(NULL)
  }
  list(
    text = .foceiUnbracket(.j$text),
    row = .j$row,
    col = .j$col,
    val = .j$val,
    h2 = as.integer(rbind(.j$h2$row, .j$h2$u, .j$h2$r, .j$h2$val)),
    dim = as.integer(c(
      .j$h2$nb,
      .j$h2$nh,
      .j$h2$nOut,
      if (!.bio) {
        any(.j$h2$dep)
      } else if (isTRUE(.j$h2$depMove)) {
        3L
      } else {
        2L
      }
    )),
    doseLines = .jump$lines,
    doseSplit = .jump$split,
    z = .zn,
    zx = .zx,
    ze = .ze,
    mfDirs = mfDirs,
    nsig = length(sigTh),
    dirSrc = as.integer(.src - 1L)
  )
}

#' The sweep's part of the pooled gradient setup: the compiled companion and the tangent map
#'
#' `tan[d, c]`: the solve's state holding the tangent of z state `c` along direction `d` (the first-
#' and second-order sensitivity states; a residual direction has none).
#' @param am augmented model (`augMod`, `hs`)
#' @return list for the C++ loader, or NULL
#' @noRd
.foceiHessianSweepSetup <- function(am) {
  .h <- am$hs
  if (is.null(.h) || !.foceiHessianSweep()) {
    return(NULL)
  }
  .fst <- rxode2::rxModelVars(am$augMod)$state
  .nz <- length(.h$z)
  if (!identical(.fst[seq_len(.nz)], .h$z)) {
    return(NULL)
  }
  .comp <- if (!is.null(.h$text)) .foceiHessianSweepCompanion(am, .h$text)
  if (is.null(.comp) || !.nlmixr2estCompileAsyncJoinAm(am)) {
    return(NULL)
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .tan <- matrix(-1L, length(.h$mfDirs) + .h$nsig, .nz)
  for (.d in seq_along(.h$mfDirs)) {
    .dn <- .h$mfDirs[.d]
    for (.c in seq_len(.nz)) {
      .x <- .h$zx[.c]
      .e <- .h$ze[.c]
      .t <- if (!nzchar(.e)) {
        match(.sens(.x, .dn), .fst)
      } else {
        .m <- match(c(.sens(.x, .dn, .e), .sens(.x, .e, .dn)), .fst)
        .m[!is.na(.m)][1]
      }
      if (!is.na(.t)) .tan[.d, .c] <- .t - 1L
    }
  }
  # the blocks of the base states that repeat the model states' layout (one per eta with tangent states), for the
  # engine's sweep on adjoints of the model states alone: entry = the base state (0-based) that is the block's copy
  # of base state c, else -1
  .zeU <- unique(.h$ze[nzchar(.h$ze)])
  # (the Laplace sweep's contracted states sigma are one more such block)
  .sg <- !nzchar(.h$ze) & startsWith(.h$zx, "rx_sg_") & sub("^rx_sg_", "", .h$zx) %in% .h$zx
  .blk <- matrix(-1L, length(.zeU) + any(.sg), .nz)
  for (.c in which(!nzchar(.h$ze) & !.sg)) {
    for (.b in seq_along(.zeU)) {
      .t <- which(.h$zx == .h$zx[.c] & .h$ze == .zeU[.b])
      if (length(.t) == 1L) .blk[.b, .c] <- .t - 1L
    }
    .t <- which(.sg & .h$zx == paste0("rx_sg_", .h$zx[.c]))
    if (length(.t) == 1L) .blk[nrow(.blk), .c] <- .t - 1L
  }
  list(
    hsTrans = .comp$trans,
    hsN = .comp$n,
    hsRow = as.integer(.h$row),
    hsCol = as.integer(.h$col),
    hsVal = as.integer(.h$val),
    hsH2 = .h$h2,
    hsDim = .h$dim,
    hsTan = as.integer(t(.tan)),
    hsBlk = as.integer(t(.blk)),
    hsNz = .nz,
    hsNeq = length(.fst),
    hsDirSrc = .h$dirSrc
  )
}

#' What the data say the sweep needs to know
#'
#' `evBad`: records the sweep does not transpose; `ss`: steady-state doses it does not cover.  With an
#' rxode2 whose pair rows cross event records (`evPairs`, nlmixr2/rxode2#2180) these are compartment-off
#' and EVID 7 records (and lagged steady-state doses in classic EVID form); EVID 2, missing-DV, MDV = 1,
#' replace and multiply records and steady-state doses (ss = 1 and ss = 2) are covered.  With an older
#' rxode2 all of them are refused.  `evBad` keeps what the rxode2 of the adjoint gradient needs; the sweep Hessian
#' serves compartment-off and EVID 7 records when `.foceiHessianSweepOffEvents()` (not with a lag time that reads
#' an eta or an estimated parameter).
#' @param ui model UI
#' @param data the fit's data
#' @return list(evOff, evBad, ss, evPairs, anySs, anyInf, anyMult, anySs2), or NULL when the data cannot be read
#'   (`evOff`: compartment-off or EVID 7 records are in the data)
#' @noRd
.foceiHessianSweepFacts <- function(ui, data) {
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (is.null(.rd)) {
    return(NULL)
  }
  names(.rd) <- toupper(names(.rd))
  .col <- function(.n) if (.n %in% names(.rd)) suppressWarnings(as.numeric(.rd[[.n]])) else numeric(0)
  .evid <- .col("EVID")
  # classic rxode2 EVIDs (> 100) carry the dose kind in their digits: the 10000s replace (4)
  # / multiply (5), the last two compartment off (30) / steady state
  .cls <- !is.na(.evid) & .evid > 100
  .wh0 <- .evid[.cls] %% 100
  .whI <- (.evid[.cls] %/% 10000) %% 10
  .ss <- any(.col("SS") > 0, na.rm = TRUE) || any(.wh0 %in% c(9, 10, 19, 20, 40))
  .cmt <- if ("CMT" %in% names(.rd)) .rd[["CMT"]] else NULL
  .cmtOff <- any(.wh0 == 30) ||
    (!is.null(.cmt) && if (is.numeric(.cmt)) any(.cmt < 0, na.rm = TRUE) else any(grepl("^\\s*-", as.character(.cmt))))
  # a missing DV or an MDV = 1 observation is solved as an EVID 2 record
  .obs <- is.na(.evid) | .evid == 0
  .dv <- .col("DV")
  .mdv <- .col("MDV")
  .noObs <- (length(.dv) == length(.evid) && any(is.na(.dv) & .obs)) ||
    (length(.mdv) == length(.evid) && any(!is.na(.mdv) & .mdv != 0 & .obs))
  .rm <- any(.evid %in% c(5, 6)) || any(.whI %in% c(4, 5))
  .evPairs <- .foceiHessianSweepEvents()
  if (.evPairs && .ss) {
    # (the classic EVIDs of a lagged steady-state dose: not looked at)
    .ss <- any(.wh0 %in% c(9, 19))
  }
  list(
    # compartment-off and EVID 7 records: what an rxode2 that forms their rows serves (.foceiHessianSweepOffEvents())
    evOff = any(.evid == 7) || .cmtOff,
    evBad = if (.evPairs) any(.evid == 7) || .cmtOff else any(.evid %in% c(2, 7)) || .noObs || .rm || .cmtOff,
    ss = .ss,
    evPairs = .evPairs,
    # for a model whose dosing modifiers read a direction: steady-state doses, infusions, multiply records
    anySs = any(.col("SS") > 0, na.rm = TRUE) || any(.wh0 %in% c(9, 10, 19, 20, 40)),
    anyInf = any(.col("RATE") != 0, na.rm = TRUE) ||
      any(.col("DUR") != 0, na.rm = TRUE) ||
      any(!(.whI %in% c(0, 4, 5))) ||
      any(!(.wh0 %in% c(1, 10))),
    anyMult = any(.evid == 6) || any(.whI == 5),
    anySs2 = any(.col("SS") == 2, na.rm = TRUE) || any(.wh0 %in% c(19, 20))
  )
}

#' Do the installed rxode2's pair rows cross event records (steady-state doses, replace / multiply,
#' records without a jump: nlmixr2/rxode2#2180)?  That rxode2 has the `allBase` argument of
#' `.rxAdjointSeeded()`.
#' @return logical
#' @noRd
.foceiHessianSweepEvents <- function() {
  .f <- .nmRxFun(".rxAdjointSeeded")
  !is.null(.f) && "allBase" %in% names(formals(.f))
}

#' Does the installed rxode2 form first-order and pair rows across compartment-off and EVID 7 records
#' (nlmixr2/rxode2#2253)?
#'
#' `rxode2::.rxAdjointDoseFixes()` reports it (an entry `cmtOff`), together with `allBase`: an engine that has both
#' reports the dose history and the on / off flags of each recorded interval.
#' `options(nlmixr2est.hessianSweepOffEvents)` (a logical) overrides it, for tests.
#' @return logical
#' @noRd
.foceiHessianSweepOffEvents <- function() {
  .o <- getOption("nlmixr2est.hessianSweepOffEvents")
  if (is.logical(.o) && length(.o) == 1L && !is.na(.o)) {
    return(.o)
  }
  .f <- .nmRxFun(".rxAdjointDoseFixes")
  .v <- if (is.null(.f)) NULL else tryCatch(.f(), error = function(e) NULL)
  .foceiHessianSweepEvents() && isTRUE(unname(.v["cmtOff"]))
}

#' `THETA[n]`/`ETA[n]` -> `THETA_n_`/`ETA_n_` (rxFromSE() writes the bracket form)
#' @param txt character
#' @return character
#' @noRd
.foceiUnbracket <- function(txt) {
  # (most texts have no bracket: the jet build calls this once per derivative)
  .w <- grepl("[", txt, fixed = TRUE)
  txt[.w] <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", txt[.w]))
  txt
}

#' The parameters of a model text: the names it reads and never assigns
#'
#' What `rxode2::rxModelVars(txt)$params` gives for the plain texts of the generated models (assignments,
#' `d/dt()`, `(0)` initial values, dosing modifiers, `param()`), without translating the whole text.
#' @param txt model text, `THETA_n_` form
#' @return character vector
#' @noRd
.foceiTextParams <- function(txt) {
  .ex <- tryCatch(parse(text = txt, keep.source = FALSE), error = function(e) NULL)
  if (is.null(.ex)) {
    return(rxode2::rxModelVars(txt)$params)
  }
  .lhs <- character(0)
  for (.e in .ex) {
    if (is.call(.e) && length(.e) == 3L && as.character(.e[[1L]])[1L] %in% c("=", "<-", "~")) {
      .l <- .e[[2L]]
      .lhs <- c(.lhs, if (is.call(.l)) c(as.character(.l[[1L]]), all.vars(.l)) else as.character(.l))
    }
  }
  setdiff(all.vars(.ex), .lhs)
}

# compiled companions, kept for the session
.foceiHessianSweepCompCache <- new.env(parent = emptyenv())

#' A compiled companion of an adjoint expansion, loaded
#' @param am augmented model (`augMod`, `adj`; `comp`: the bundle's compiled companion, when it has one)
#' @param text the companion's text (the VJP companion)
#' @return its `trans`, state count and model, or NULL when it does not build
#' @noRd
.foceiHessianSweepCompanion <- function(am, text) {
  .key <- digest::digest(list(rxode2::rxModelVars(am$augMod)$md5, text))
  .m <- get0(.key, envir = .foceiHessianSweepCompCache, inherits = FALSE)
  # the fit's model bundle carries the compiled companion (from this session or the on-disk cache)
  if (is.null(.m) && inherits(am$comp, "rxode2")) {
    .m <- am$comp
    assign(.key, .m, envir = .foceiHessianSweepCompCache)
  }
  # a library another fit unloaded is loaded again; the engine resolves the dydt by name
  if (!is.null(.m) && !isTRUE(tryCatch(rxode2::rxDynLoad(.m), error = function(e) FALSE))) {
    .m <- NULL
  }
  if (is.null(.m)) {
    .m <- tryCatch(
      {
        .m <- rxode2::.rxAdjointVjpModel(am$augMod, text, optExpression = TRUE)
        .j <- get0(".rxCompileAsyncJoinModel", envir = asNamespace("rxode2"), inherits = FALSE)
        if (is.function(.j)) {
          .j(.m)
        }
        if (!isTRUE(rxode2::rxDynLoad(.m))) {
          stop("the companion's library could not be loaded", call. = FALSE)
        }
        .m
      },
      error = function(e) NULL
    )
    if (is.null(.m)) {
      return(NULL)
    }
    if (length(ls(.foceiHessianSweepCompCache, all.names = TRUE)) >= 64L) {
      rm(list = ls(.foceiHessianSweepCompCache, all.names = TRUE), envir = .foceiHessianSweepCompCache)
    }
    assign(.key, .m, envir = .foceiHessianSweepCompCache)
  }
  .mv <- rxode2::rxModelVars(.m)
  list(trans = .mv$trans, n = length(.mv$state), model = .m)
}

#' The compiled companion of an outer model (its sweep or adjoint tables), for the fit's model bundle
#' @param am outer-model list (`hs` or `adj`), or NULL
#' @return rxode2 model, or NULL
#' @noRd
.foceiHessianSweepCompanionOf <- function(am) {
  .text <- if (!is.null(am$hs)) am$hs$text else am$adj$jacComp$text
  if (is.null(.text)) {
    return(NULL)
  }
  tryCatch(.foceiHessianSweepCompanion(am, .text)$model, error = function(e) NULL)
}

#' Read the data facts the sweep Hessian's decline table needs (trust fits that ask for it)
#' @param ui model UI holding the fit's control
#' @param data the fit's data
#' @return invisibly NULL
#' @noRd
.foceiHessianSweepPrepare <- function(ui, data) {
  if (
    (.foceiHessianSweep() && (.foceiHessianSweepOpt(ui) || .foceiCovSweepOpt(ui))) ||
      (.foceiLapHOn() && .foceiLapAdjScope(ui))
  ) {
    rxode2::rxAssignControlValue(ui, "hessianSweepFacts", .foceiHessianSweepFacts(ui, data))
    # an ll() / est = "laplace" fit: the facts the Laplace decline table reads
    if (.foceiSweepOn() && .foceiLapAdjScope(ui)) {
      rxode2::rxAssignControlValue(ui, "adjointDataFacts", .foceiAdjointFacts(ui, data))
    }
  }
  invisible(NULL)
}

#' What the fit's doses are, for a sweep model whose dosing modifiers read a direction
#' @param ui model UI holding the fit's control (the data facts of a trust fit that asks for the sweep)
#' @return letters `m` (multiply records), `2` (ss = 2 doses), `s` (steady-state doses), `i` (infusions); `NA` when
#'   the data facts are not known or the installed rxode2's pair rows do not cross event records
#' @noRd
.foceiHessianSweepDoses <- function(ui) {
  .f <- rxode2::rxGetControl(ui, "hessianSweepFacts", NULL)
  if (!isTRUE(.f$evPairs)) {
    return(NA_character_)
  }
  paste0(
    "",
    if (isTRUE(.f$anyMult)) "m",
    if (isTRUE(.f$anySs2)) "2",
    if (isTRUE(.f$anySs)) "s",
    if (isTRUE(.f$anyInf)) "i"
  )
}

#' The dummy states of the event translation for the sweep model's dose-jump tangents
#'
#' The data are translated once for every model of the fit, with dummy states in the order of the sweep model's
#' states: its first-order tangents carry the `rx_as_<state>_<direction>` names the translation looks for.
#' @param fm the fit's model bundle
#' @return list(states, line, props) like the adjoint's `doseSplit`, or `NULL`
#' @noRd
.foceiHessianSweepDoseStates <- function(fm) {
  .sp <- fm$outerSweepMeta$hs$doseSplit
  if (is.null(.sp) || !inherits(fm$outerSweep, "rxode2")) {
    return(NULL)
  }
  .fst <- rxode2::rxModelVars(fm$outerSweep)$state
  .sens <- grepl("^rx__sens_", .fst)
  .first <- .sens & !grepl("_BY_.*_BY_", .fst)
  .nm <- .fst
  .nm[.first] <- sub("^rx__sens_(.+)_BY_(.+)__$", "rx_as_\\1_\\2", .fst[.first])
  .nm[.sens & !.first] <- sprintf("rx_dummy_%d_", which(.sens & !.first))
  list(states = .nm, line = .sp$line, props = .sp$props)
}

#' The dose jump of the sweep model's tangent states along the directions a dosing modifier reads
#'
#' The sweep model solves the tangents along every direction (etas, and the thetas that have no eta to borrow
#' from); a bioavailability, lag time, rate or duration that reads one of them needs the tangent state of the
#' dosed compartment dosed too (`.rxAdjointDoseTangents()`, as for an eta of the adjoint's model): the
#' model lines give the copies' modifiers, the event translation their records.  Without them the tangent
#' along a dose-modifier theta stays at zero and the sweep Hessian has no row or column for it.
#' @param lines the model text's lines
#' @param ode the state each line differentiates ("" for the others)
#' @param st base states
#' @param mfDirs model directions with integrated state sensitivities
#' @param facts the data's adjoint facts
#' @return list(lines = model lines, split = list(line, props) of the translation's dummy states) (both empty when
#'   no modifier reads a direction), or the reason it is not covered
#' @noRd
.foceiHessianSweepDoseJumps <- function(lines, ode, st, mfDirs, facts) {
  .dose <- grep("^\\s*(f|alag|lag|rate|dur)\\(", lines, value = TRUE)
  .tan <- function(.j, .k) {
    .n <- paste0("rx__sens_", .j, "_BY_", .k, "__")
    if (.n %in% ode) .n else NA_character_
  }
  .j <- .foceiAdjointDoseJumps(c(lines[ode %in% st], .dose), .dose, mfDirs, .tan, facts, all = TRUE)
  if (is.character(.j) || !length(.j$lines)) {
    return(if (is.character(.j)) .j else list(lines = character(0), split = NULL))
  }
  .l <- .foceiUnbracket(.j$lines)
  # (the translation's dummy states carry the names the event translation looks for)
  .as <- function(.x) {
    gsub("rx__sens_([A-Za-z0-9_.]+?)_BY_([A-Za-z0-9_.]+?)__(?=[,) =]|$)", "rx_as_\\1_\\2", .x, perl = TRUE)
  }
  list(
    lines = .l,
    split = list(
      line = .as(.l[1L]),
      props = sub("=.*$", "=1", .as(grep("^\\s*(f|alag|rate|dur)\\(rx__sens_", .l, value = TRUE)))
    )
  )
}

#' Why the sweep Hessian of an adjointGrad fit cannot serve a lag time, rate or duration that reads a direction
#'
#' The sweep model's tangent states are dosed (`.foceiHessianSweepDoseJumps()`) for a bioavailability that reads
#' an eta or a theta.  The tangents of a lag time, rate or duration need records of their own that the pooled
#' event translation does not give them: the sweep would leave their rows at zero.
#' @param ui model UI
#' @return the reason, or `NULL`
#' @noRd
.foceiHessianSweepAdjDoseWhy <- function(ui) {
  if (.foceiHessianSweepLagReadsDir(ui, c("alag", "lag", "rate", "dur"))) {
    "a lag time, rate or duration that reads an eta or an estimated parameter is not covered with adjointGrad"
  }
}
