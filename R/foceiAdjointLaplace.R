#' The Laplace adjoint gradient (`adjointGrad = TRUE` on an ll() / est = "laplace" fit)
#'
#' The exact Laplace objective needs the gradient of log det of the inner Hessian.  The route is the FOCEI
#' adjoint route (`adjSolve` in `inner.cpp`) with the manuscript's contracted model: the log-density of an
#' observation is the model output L (the seeds are the numbers c = 1, c' = c'' = 0), and the adjoint model is the
#' FOCEI one (x, S = dx/deta) plus one contracted second-order state per state,
#' sigma = sum_kl W_kl d2x/deta_k deta_l, with the weights W = H^-1 / 2 as per-subject parameters: H is the exact
#' inner Hessian the objective evaluation at the same parameters computed.  The outputs are (L, a_k = dL/deta_k,
#' kappa = tr(W d2L/deta2)).  One forward solve and one backward sweep per subject.  This file builds the model and
#' its decline table; the seeds and the assembly are in `inner.cpp` (`lap*`).
#' @noRd
NULL

#' Reasons the Laplace adjoint gradient keeps the forward gradient, beyond the FOCEI adjoint's own table
#'
#' One named list of `function(x)` checks, each returning the reason or `NULL`.  `control` runs on the UI
#' and the data facts before anything is built, `text` on the model while E is built.
#' @noRd
.foceiLapAdjTable <- list(
  control = list(
    rxode2 = function(x) if (!.foceiAdjointRxOk()) "the installed rxode2 does not provide the discrete adjoint",
    fast = function(x) {
      if (!isTRUE(rxode2::rxGetControl(x$ui, "fast", FALSE))) "the adjoint gradient needs fast = TRUE"
    },
    trustHessian = function(x) {
      if (identical(rxode2::rxGetControl(x$ui, "outerTrustHessian", "auto")[1L], "analytic")) {
        "outerTrustHessian = \"analytic\" is not covered"
      }
    },
    solver = function(x) {
      .n <- .foceiAdjointSolver(x$ui)
      if (!identical(.n, "liblsoda")) paste0("the '", .n, "' solver is not covered (liblsoda only)")
    },
    etaPolish = function(x) {
      if (!identical(as.character(rxode2::rxGetControl(x$ui, "etaPolish", "none")), "none")) {
        "etaPolish is not covered (etaPolish = \"none\")"
      }
    },
    clamp = function(x) if (.llikClampLaplace(x$ui)) "a finite llikLow / llikHi with nAGQ = 1 is not covered",
    center = function(x) {
      .c <- rxode2::rxGetControl(x$ui, "agqCenter", "mode")[1L]
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) == 1L && !identical(.c, "mode")) {
        paste0("agqCenter = \"", .c, "\" with nAGQ = 1 is not covered")
      }
    },
    # the weights come from the exact inner Hessian: a conditional log-determinant is another objective
    det = function(x) .foceiAdjointTable$control$det(x),
    linCmt = function(x) if (.foceiUsesLinCmt(x$ui)) "a linCmt() model is not covered",
    lambda = function(x) if (length(x$dir$lamNames)) "an estimated boxCox/yeoJohnson lambda is not covered",
    events = function(x) {
      if (isTRUE(x$facts$evBad)) {
        "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
      }
    },
    steady = function(x) if (isTRUE(x$facts$ss)) "steady-state doses are not covered",
    # (with an rxode2 that crosses steady-state records `ss` is FALSE, and SS = 1 is covered; SS = 2 is wrong in
    # the engine)
    ss2 = function(x) {
      if (isTRUE(x$facts$anySs2) && !.foceiAdjointDoseCaps()[["ss2"]]) "steady-state doses with SS = 2 are not covered"
    },
    censoring = function(x) {
      if (isTRUE(x$facts$cens)) {
        # the plain AGQ node model carries no censoring outputs
        if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) {
          return("censored observations are not covered with nAGQ > 1")
        }
        .foceiLapAdjCensWhy(x$ui)
      }
    },
    # the sweep Hessian (in place of `censoring`): the censored normal or t density of the transformed (f, r), as the
    # forward gradient's kernel scores it; a row of an endpoint with no censored form stays uncensored
    censSweep = function(x) {
      if (isTRUE(x$facts$cens) && !.foceiLapCensOk(x$ui)) {
        "censored observations (CENS / LIMIT) need a Gaussian or t endpoint (one df)"
      }
    }
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    doseMod = function(x) {
      # an eta in a dosing modifier moves the second-order state at the dose: rxode2 forms that jump for a modeled
      # duration or rate (.foceiAdjointDoseJumps(), which declines what the installed rxode2 does not form)
      .eta <- function(.fn) {
        any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", x$dose[grepl(paste0("^\\s*(", .fn, ")\\("), x$dose)]))
      }
      if (.eta("f|alag|lag")) {
        return("an eta in a bioavailability or lag is not covered")
      }
      # (the window copies of the second-order jump are not built for steady-state records)
      if (.eta("rate|dur") && (isTRUE(x$facts$anySs) || isTRUE(x$facts$ss))) {
        "an eta in a modeled rate or duration with steady-state doses is not covered"
      }
    },
    pkTime = function(x) {
      if (any(grepl("(?<![A-Za-z0-9_.])rx_time_pk(?![A-Za-z0-9_.])", x$lines, perl = TRUE))) {
        "time in a statement that reads no state is not covered"
      }
    }
  )
)

#' Why censored observations keep the Laplace adjoint off, or `NULL`
#'
#' A censored row of a Gaussian, t or cauchy endpoint (any transform) is scored by the censored normal or t density
#' on the transformed scale; the objective scores censored rows of the other ll() endpoints by their own density.
#' The censored t density is seeded for a constant nu only (`dt(5)` fixes it; `nu <- 5` estimates it).
#' @param ui model UI
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjCensWhy <- function(ui) {
  .ini <- ui$iniDf
  if (any(ui$predDfFocei$distribution == "t") && any(.ini$err %in% "t" & !.ini$fix)) {
    return("censored observations (CENS / LIMIT) of a t endpoint with an estimated nu are not covered")
  }
  NULL
}

#' The checks of the Laplace decline table the sweep Hessian's model leaves out: it is evaluated at the objective's
#' modes (polished or not), serves trust's analytic Hessian itself, and covers censoring by `censSweep`
#' @noRd
.foceiLapSweepSkip <- c("trustHessian", "etaPolish", "censoring")

#' First reason of one stage of the Laplace decline table
#' @param stage `"control"` or `"text"`
#' @param x the stage's input
#' @param skip names of checks left out (`.foceiLapSweepDecline()`)
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjDeclines <- function(stage, x, skip = character(0)) {
  .tab <- .foceiLapAdjTable[[stage]]
  for (.chk in .tab[setdiff(names(.tab), skip)]) {
    .why <- .chk(x)
    if (!is.null(.why)) {
      return(.why)
    }
  }
  NULL
}

#' Is this an ll() / est = "laplace" fit the Laplace adjoint may take (before the decline table)?
#' @param ui model UI
#' @return logical
#' @noRd
.foceiLapAdjScope <- function(ui) {
  isTRUE(tryCatch(.foceiLLGradInScope(ui), error = function(e) FALSE))
}

#' Why the Laplace adjoint declines this fit at set-up, or `NULL`
#' @param x list(ui, dir, facts)
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjDecline <- function(x, skip = character(0)) .foceiLapAdjDeclines("control", x, skip)

#' The first control reason the Laplace sweep Hessian declines, or `NULL`
#'
#' The adjoint gradient's table without the rows about that gradient alone (censoring is covered by `censSweep`); the
#' solver rule is the sweep's own
#' (`.foceiHessianSweepSolverWhy()`): the sweep solves its model itself, the adjoint reverses the fit's solve.  The
#' matrix is evaluated at the objective's modes, polished or not.
#' @param x list(ui, dir, facts)
#' @noRd
.foceiLapSweepDecline <- function(x) {
  .why <- .foceiHessianSweepSolverWhy(rxode2::rxGetControl(x$ui, "rxControl", rxode2::rxControl()))
  # (the table's adjoint gradient covers quadrature, the sweep does not)
  if (is.null(.why) && as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) {
    .why <- "adaptive quadrature (nAGQ > 1) is not covered"
  }
  if (is.null(.why)) .foceiLapAdjDecline(x, skip = c(.foceiLapSweepSkip, "solver")) else .why
}


#' The second-order eta model of the log-density and its adjoint expansion
#'
#' @param ui model UI
#' @param dir direction set of the ll() route (`.foceiOuterDirsLL()`)
#' @param split `.foceiAdjointSplit()` of that direction set
#' @param sweep `TRUE`: the sweep Hessian's model (`.foceiLapSweepModel()`): the same E with its tangent states
#'   along every direction and the second-derivative companion, in place of the gradient's adjoint expansion
#' @return the outer-model list `rxUiGet.foceiOuter()` returns, or `NULL` with the reason in
#'   `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapAugModel <- function(ui, dir, split, sweep = FALSE, plain = FALSE) {
  .key <- tryCatch(
    paste0(
      if (sweep) {
        "lapSweep|"
      } else if (plain) {
        "lapplain|"
      } else {
        "lap|"
      },
      rxUiGet.foceiModelDigest(list(ui)),
      "|",
      paste(c(split$dirs, split$adjTheta, split$type, split$scale), collapse = ","),
      "|",
      paste(unlist(split$facts), collapse = ",")
    ),
    error = function(e) NULL
  )
  if (!is.null(.key)) {
    .hit <- get0(.key, envir = .foceiAnalyticAugCache, inherits = FALSE)
    if (!is.null(.hit)) {
      return(.hit)
    }
  }
  if (.modelDoseDependence(ui)$depends) {
    return(.foceiAnalyticNote("a dose the model gives whose amount or time depends on a parameter"))
  }
  .foceiAnalyticNote(NULL)
  .res <- tryCatch(.foceiLapAugBuild(ui, dir, split, .key, sweep, plain), error = function(e) {
    .foceiAnalyticNote(conditionMessage(e))
  })
  if (!is.null(.key) && !is.null(.res)) {
    assign(.key, .res, envir = .foceiAnalyticAugCache)
  }
  .res
}

#' Names of the weight parameters W_kl (k <= l, l outer) of the contracted model
#' @param q number of etas
#' @noRd
.foceiLapWNames <- function(q) {
  unlist(lapply(seq_len(q), function(.l) paste0("rx_lw_", seq_len(.l), "_", .l, "_")))
}

#' The model text without its first-order layout's fingerprint lines
#'
#' They are not the augmented model's: rxode2() would refuse the adjoint states and contracted states as
#' "other d/dt()" and the fit would fall back to the forward route.
#' @param txt model text
#' @return its other lines
#' @noRd
.foceiDropSensFp <- function(txt) {
  grep("^rx__sensEvFp__", unlist(strsplit(as.character(txt), "\n")), value = TRUE, invert = TRUE)
}

#' The prediction of a censored row on the transformed scale (`NULL` without one)
#'
#' `rx_pred_f_` is the untransformed prediction; the endpoint's transform (rxTBS(), as `rx_pred_` writes it) puts
#' it on the scale of the transformed DV and LIMIT the censored density reads.
#' @param s symengine environment of the model
#' @return symengine expression or `NULL`
#' @noRd
.foceiLapCensPred <- function(s) {
  .pf <- get0("rx_pred_f_", envir = s, inherits = FALSE)
  if (is.null(.pf)) {
    return(NULL)
  }
  .pf <- symengine::S(.pf)
  .yj <- get0("rx_yj_", envir = s, inherits = FALSE)
  if (is.null(.yj) || isTRUE(tryCatch(as.numeric(.yj) %% 10 == 2, error = function(e) FALSE))) {
    # untransformed
    return(.pf)
  }
  .arg <- lapply(c("rx_lambda_", "rx_yj_", "rx_low_", "rx_hi_"), function(.v) symengine::S(get(.v, envir = s)))
  do.call(symengine::Function("rxTBS"), c(list(.pf), .arg))
}

# one build of the model; see .foceiLapAugModel
.foceiLapAugBuild <- function(ui, dir, split, .key, sweep = FALSE, plain = FALSE) {
  # (rxUiGet.loadPruneSens() directly, not `ui$loadPruneSens`: the closed-form llik() build must not be left in the
  # ui's cache, where the objective's own model would pick it up and drop the densities' constants)
  # (a censored fit: with the real variance in rx_r_, as the inner model of such a fit has it)
  .oCens <- nlmixr2global$rxCensNuFix
  if (isTRUE(split$facts$cens)) {
    nlmixr2global$rxCensNuFix <- TRUE
  }
  on.exit(nlmixr2global$rxCensNuFix <- .oCens, add = TRUE)
  .s <- .foceiWithLlik(.foceiLoadPruneSens(list(ui), linCmtLag = TRUE))
  .s$..scaleSens <- NULL
  .st <- rxode2::rxStateOde(.s)
  .eta <- split$dirs
  .q <- length(.eta)
  if (.q < 1L || length(.st) < 1L) {
    return(.foceiAnalyticNote("a model without states or etas is not covered"))
  }
  # the dosing modifiers, as the FOCEI adjoint model carries them
  .dose <- vapply(
    .foceiAnalyticDoseVars(.s),
    function(.v) {
      .m <- regmatches(.v, regexec("^rx_(f|lag|alag|rate|dur)_(.+)_$", .v))[[1]]
      .e <- get(.v, envir = .s)
      paste0(if (.m[2L] == "lag") "alag" else .m[2L], "(", .m[3L], ")=", rxode2::rxFromSE(.e))
    },
    character(1)
  )
  .pastLines <- .s$..pastLines
  if (is.null(.pastLines)) {
    .pastLines <- character(0)
  }
  .why <- .foceiLapAdjDeclines(
    "text",
    list(lines = character(0), dose = .dose, pastLines = .pastLines, facts = split$facts)
  )
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  # a modeled f()/alag()/rate()/dur() of the sweep needs every state and tangent present (rxode2's event jumps
  # address a dense layout): this one build is unpruned
  .doseDir <- sweep &&
    any(vapply(c(.eta, split$adjTheta), function(.d) any(.foceiReads(.foceiUnbracket(.dose), .d)), NA))
  if (.doseDir) {
    .oPrune <- .s$..nmSensPrune
    .s$..nmSensPrune <- FALSE
    on.exit(.s$..nmSensPrune <- .oPrune, add = TRUE)
  }
  rxode2::.rxJacobian(.s, c(.st, .eta, if (sweep) split$adjTheta))
  # the states, in the order of the inner Hessian model (its pool peers read this model's states by position)
  .s1 <- paste(.foceiDropSensFp(.nmRxSens(.s, .eta)), collapse = "\n")
  if (.doseDir && length(.s$..sensZero)) {
    return(.foceiAnalyticNote("the sweep of a modeled dose quantity needs unpruned sensitivities"))
  }
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  .Dn <- function(.e, .v) symengine::D(symengine::S(.e), .foceiSEsym(.v))
  # the tangent states by their sensitivity names (`.foceiAdjointBody()` renames them to base states)
  .ren1 <- function(.x, .p) paste0("rx__sens_", .x, "_BY_", .p, "__")
  .sym1 <- function(.x, .p) {
    if (.ren1(.x, .p) %in% .s$..sensZero) symengine::S(0) else symengine::Symbol(.ren1(.x, .p))
  }
  .g1 <- function(.ex, .p) {
    .e <- .Dn(.ex, .p)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sym1(.j, .p)
    }
    .e
  }
  # sigma_x = sum_kl W_kl d2x / deta_k deta_l is a state, W_kl (k <= l) are parameters; .g2n is the second
  # derivative of an expression along the tangents of two etas (without the second-order state term), .con the
  # W-contraction of an expression: its gradient times sigma plus sum_kl W_kl f2(k, l)
  .g2n <- function(.ex, .p, .r) {
    .gq <- .g1(.ex, .r)
    .e <- .Dn(.gq, .p)
    for (.k in .st) {
      .e <- .e + .Dn(.gq, .k) * .sym1(.k, .p)
    }
    .e
  }
  .wNames <- .foceiLapWNames(.q)
  .wK <- sequence(seq_len(.q))
  .wL <- rep(seq_len(.q), seq_len(.q))
  .sg <- function(.x) paste0("rx_sg_", .x)
  .con <- function(.ex, .f2) {
    .e <- symengine::S(0)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * symengine::Symbol(.sg(.j))
    }
    for (.i in seq_along(.wNames)) {
      .t <- .f2(.eta[.wK[.i]], .eta[.wL[.i]])
      .e <- .e + (if (.wK[.i] == .wL[.i]) 1L else 2L) * symengine::Symbol(.wNames[.i]) * .t
    }
    .e
  }
  # .con(.ex, .g2n) on shared factors V = S W and Q = S V' (one node each, so the shared text holds them once):
  #   e_x sigma + sum_kl W_kl e_(eta_k eta_l) + 2 sum_jk e_(eta_k x_j) V_jk + sum_ij e_(x_i x_j) Q_ij (W symmetric)
  .wSym <- function(.k, .l) symengine::Symbol(sprintf("rx_lw_%d_%d_", min(.k, .l), max(.k, .l)))
  .vMat <- lapply(.st, function(.j) {
    lapply(seq_len(.q), function(.k) {
      .e <- symengine::S(0)
      for (.l in seq_len(.q)) {
        .e <- .e + .wSym(.k, .l) * .sym1(.j, .eta[.l])
      }
      .e
    })
  })
  .conG <- function(.ex) {
    .e <- symengine::S(0)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * symengine::Symbol(.sg(.j))
    }
    .d1 <- lapply(.eta, function(.p) .Dn(.ex, .p))
    for (.i in seq_along(.wNames)) {
      .t <- .Dn(.d1[[.wK[.i]]], .eta[.wL[.i]])
      .e <- .e + (if (.wK[.i] == .wL[.i]) 1L else 2L) * symengine::Symbol(.wNames[.i]) * .t
    }
    for (.a in seq_along(.st)) {
      .dx <- .Dn(.ex, .st[.a])
      for (.k in seq_len(.q)) {
        .e <- .e + 2L * .Dn(.d1[[.k]], .st[.a]) * .vMat[[.a]][[.k]]
      }
      for (.b in .a:length(.st)) {
        .h <- .Dn(.dx, .st[.b])
        .qab <- symengine::S(0)
        for (.k in seq_len(.q)) {
          .qab <- .qab + .sym1(.st[.a], .eta[.k]) * .vMat[[.b]][[.k]]
        }
        .e <- .e + (if (.a == .b) 1L else 2L) * .h * .qab
      }
    }
    .e
  }
  # the sweep differentiates its expressions (tangents), so it keeps the full second derivatives
  .conK <- function(.ex) {
    if (sweep) {
      .con(.ex, function(.p, .r) .g2n(.ex, .p, .r))
    } else {
      .conG(.ex)
    }
  }
  .pred <- symengine::S(get("rx_pred_", envir = .s, inherits = FALSE))
  # initial conditions: x(0) and its first and second sensitivities
  .icDone <- trimws(sub("\\(0\\)=.*$", "", grep("\\(0\\)=", unlist(strsplit(.s1, "\n")), value = TRUE)))
  .emitIc <- function(.cmt, .expr) {
    if (.cmt %in% .s$..sensZero && !identical(.toRx(.expr), "0")) {
      stop("pruned sensitivity with a nonzero initial value", call. = FALSE)
    }
    if (identical(.toRx(.expr), "0") || .cmt %in% .icDone) character(0) else paste0(.cmt, "(0)=", .toRx(.expr))
  }
  .icL <- character(0)
  .icSe <- list()
  for (.x in .st) {
    .ic <- tryCatch(get(paste0("rx_", .x, "_ini_0__"), .s), error = function(e) NULL)
    if (is.null(.ic)) {
      next
    }
    if (!(.x %in% .icDone)) {
      .icL <- c(.icL, paste0(.x, "(0)=", .toRx(.ic)))
    }
    for (.p in .eta) {
      .icL <- c(.icL, .emitIc(.ren1(.x, .p), .Dn(.ic, .p)))
    }
    .icSe[[.x]] <- .con(symengine::S(0), function(.p, .r) .Dn(.Dn(.ic, .p), .r))
    .e <- .toRx(.icSe[[.x]])
    if (!identical(.e, "0")) {
      .icL <- c(.icL, paste0(.sg(.x), "(0)=", .e))
    }
  }
  .sgSe <- lapply(stats::setNames(.st, .st), function(.x) {
    .f <- symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s))
    .conG(.f)
  })
  .sgOde <- paste0("d/dt(", .sg(.st), ")=", vapply(.sgSe, .toRx, ""))
  .baseOde <- vapply(
    .st,
    function(.x) paste0("d/dt(", .x, ")=", .toRx(get(paste0("rx__d_dt_", .x, "__"), .s))),
    ""
  )
  # outputs: L, a_k, kappa; the expansion, the reversal check's map and the companion as the FOCEI route has them
  .P2 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)[0L, , drop = FALSE]
  .outs <- c(
    rx_predf_ = .toRx(.pred),
    setNames(vapply(.eta, function(.p) .toRx(.g1(.pred, .p)), ""), paste0("rx_f1_", .eta)),
    rx_lkap_ = .toRx(.conK(.pred))
  )
  .cSe <- NULL
  .cAux <- NULL
  if (isTRUE(split$facts$cens)) {
    # censored observations: the transformed prediction, the variance, their eta derivatives and their
    # W-contractions (the censored density's arguments) are outputs too, then the row's transform, which the
    # censored density applies to DV and LIMIT, and the t degrees of freedom.  A row with no positive variance (an
    # endpoint without one, as ll()) is scored by its own density, as the objective scores it.
    .pf <- .foceiLapCensPred(.s)
    .rr <- get0("rx_r_", envir = .s, inherits = FALSE)
    if (is.null(.pf) || is.null(.rr)) {
      .pf <- .rr <- symengine::S(0)
    }
    .rr <- symengine::S(.rr)
    .nu <- get0("rx_nu_", envir = .s, inherits = FALSE)
    if (!is.null(.nu) && any(.rxFoceiCarryFreeSyms(symengine::S(.nu)) %in% c(.eta, split$adjTheta))) {
      return(.foceiAnalyticNote("censored observations of a t endpoint with an estimated nu are not covered"))
    }
    # the transform and df columns are plain outputs: the sweep's tangent layout (.cSe) does not carry them
    .tbs <- vapply(
      c("rx_yj_", "rx_lambda_", "rx_low_", "rx_hi_", "rx_nu_"),
      function(.v) {
        .e <- get0(.v, envir = .s, inherits = FALSE)
        if (is.null(.e)) "0" else .toRx(symengine::S(.e))
      },
      ""
    )
    .cSe <- c(
      list(rx_cf_ = .pf, rx_cr_ = .rr),
      setNames(lapply(.eta, function(.p) .g1(.pf, .p)), paste0("rx_cf1_", .eta)),
      setNames(lapply(.eta, function(.p) .g1(.rr, .p)), paste0("rx_cr1_", .eta)),
      list(rx_ckf_ = .conG(.pf), rx_ckr_ = .conG(.rr))
    )
    .outs <- c(.outs, vapply(.cSe, .toRx, ""))
    # the adjoint's transform and df columns are plain outputs; the sweep carries them as `.cAux`
    if (!sweep) {
      .outs <- c(.outs, setNames(.tbs, c("rx_cyj_", "rx_clam_", "rx_clo_", "rx_chi_", "rx_cnu_")))
    }
    # the sweep of a transformed or t endpoint: each row's transform and df (values, not moving with a direction)
    if (sweep && .foceiLapCensAux(ui)) {
      .ex <- .foceiLapCensAuxExprs(ui, .s, c(.st, .eta, split$adjTheta, .foceiLapEstThetas(ui)))
      if (is.null(.ex)) {
        return(.foceiAnalyticNote("a censored endpoint's transform or t df that moves with a parameter is not covered"))
      }
      .cAux <- vapply(.ex, .toRx, "")
    }
  }
  if (sweep) {
    return(.foceiLapSweepModel(
      ui,
      .s,
      split,
      .key,
      c(.baseOde, .dose, .s1, .sgOde),
      .icL,
      .outs,
      .wNames,
      .sgSe,
      .icSe,
      .cSe,
      .cAux,
      doseDir = .doseDir
    ))
  }
  .adj <- if (plain) {
    # the states-only node model of an AGQ gradient: the base states, no tangents, no sigma, the output L alone
    .outsP <- c(rx_predf_ = .toRx(.pred))
    .foceiAdjointBody(
      paste(
        c(.baseOde, .dose, .s1, .icL[!grepl("rx__sens_|rx_sg_", .icL)], paste0(names(.outsP), "=", .outsP)),
        collapse = "\n"
      ),
      .st,
      .eta,
      .dose,
      .pastLines,
      split,
      outs = names(.outsP),
      plain = TRUE,
      mtime = as.character(.s$..mtime)
    )
  } else {
    .foceiAdjointBody(
      paste(c(.baseOde, .dose, .s1, .sgOde, .icL, paste0(names(.outs), "=", .outs)), collapse = "\n"),
      .st,
      .eta,
      .dose,
      .pastLines,
      split,
      outs = names(.outs),
      mtime = as.character(.s$..mtime),
      lap = list(weight = function(.k, .l) sprintf("rx_lw_%d_%d_", match(.k, .eta), match(.l, .eta)))
    )
  }
  if (is.character(.adj)) {
    return(.foceiAnalyticNote(.adj))
  }
  # (a closed-form density reads `pi` as a parameter the second-order inner model does not have: the constant)
  .piK <- function(.t) gsub("(?<![A-Za-z0-9_.])pi(?![A-Za-z0-9_.(])", "M_PI", .t, perl = TRUE)
  .adj$jacComp$text <- .piK(.adj$jacComp$text)
  .txt <- .piK(.adj$text)
  .cores <- .optExprCores(ui)
  .modTxt <- .txt
  if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
    .modTxt <- tryCatch(
      rxode2::rxOptExpr(.modTxt, "Laplace adjoint model", parallel = .cores),
      error = function(e) .modTxt
    )
  }
  .param <- .uiGetThetaEtaParams(ui, TRUE)
  .param <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .param))
  .cmtPre <- ui$foceiCmtPreModel
  .mtime <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .mtimeLinesStr(.s)))
  .cmtPre <- .addPreModelLines(.cmtPre, ui$interpLinesStr, .mtime)
  .modTxt <- paste(c(.param, .cmtPre, .modTxt, .foceiToCmtLinesAndDvid(ui)), collapse = "\n")
  # the shared parameters in the solve pool's order, the weights LAST: they are set per subject in a private copy
  # of the subject's parameter vector (OdeSwapParScope)
  .modTxt <- if (plain) {
    .foceiPoolParamLine(.modTxt, drop = .wNames)
  } else {
    .foceiPoolParamLine(.modTxt, .wNames)
  }
  .augMod <- .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  if (!plain && !identical(utils::tail(rxode2::rxModelVars(.augMod)$params, length(.wNames)), .wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .lhs <- rxode2::rxModelVars(.augMod)$lhs
  if (!plain) {
    .adj$lap <- list(kap = match("rx_lkap_", .lhs) - 1L)
  }
  if (!plain && isTRUE(split$facts$cens)) {
    .ic <- match(names(.outs)[-seq_len(.q + 2L)], .lhs)
    if (anyNA(.ic) || !identical(.ic, .ic[1L] + seq_along(.ic) - 1L)) {
      return(.foceiAnalyticNote("the censoring outputs of the adjoint model are not in order"))
    }
    .adj$lap$cens <- .ic[1L] - 1L
  }
  .P0 <- .P2[0L, , drop = FALSE]
  list(
    augMod = .augMod,
    dirs = .eta,
    ndir = length(.eta),
    fDirs = .eta,
    st = .st,
    P2 = .P2,
    P2r = .P0,
    hasRvar = FALSE,
    sigTh = integer(0),
    hasTrans = FALSE,
    cols = .foceiAnalyticCols(.eta, .eta, .P2, .P0, integer(0)),
    cores = .cores,
    key = .key,
    minimal = FALSE,
    adj = .adj,
    hs = NULL,
    text = .modTxt
  )
}

#' The lines of the sweep model of a modeled dose quantity in the order of its solve's states
#' @param lines text blocks: base equations, dosing modifiers, first-order tangent equations, initial values
#' @param t2 the second-order tangent blocks (their states come last)
#' @param target the first-order states in the wanted order
#' @return the lines (the d/dt() lines in target order, the dosing modifiers, the second-order blocks, the initial
#'   values), or `NULL` when a line is not one of these or a state is missing
#' @noRd
.foceiLapSweepOrder <- function(lines, t2, target) {
  .l <- trimws(unlist(strsplit(lines, "\n", fixed = TRUE)))
  .l <- .l[nzchar(.l)]
  .re <- "^d/dt\\(\\s*([^) ]+)\\s*\\).*$"
  .isOde <- grepl(.re, .l)
  .isIc <- grepl("^[A-Za-z0-9_.]+\\(0\\)\\s*=", .l)
  .isDose <- grepl("^(f|alag|lag|rate|dur)\\(", .l)
  .nm <- ifelse(.isOde, sub(.re, "\\1", .l), "")
  .i <- match(target, .nm)
  if (anyNA(.i) || anyDuplicated(.nm[.isOde]) || any(!(.isOde | .isIc | .isDose)) || any(!(.nm[.isOde] %in% target))) {
    return(NULL)
  }
  c(.l[.i], .l[.isDose], t2, .l[.isIc])
}

#' The sweep Hessian's model of an ll() / est = "laplace" fit (`options(nlmixr2est.outerHessianSweep = TRUE)`)
#'
#' The contracted model E = (x, S, sigma) of the Laplace adjoint gradient with, as further states of the same
#' solve, the tangents of E along every direction (the etas and the thetas without a random effect): those of x
#' and S are the first- and second-order sensitivity states of the minimal FOCEI grid, those of sigma are
#' `rx__sens_rx_sg_<x>_BY_<dir>__`.  The companion is the FOCEI sweep's (`.foceiHessianSweepBody()`) over E with
#' the outputs (L, a_k, kappa).  It is a model of its own (bundle entry `outerSweep`), whatever computes the gradient.
#' @param ui model UI
#' @param s the symengine model environment of `.foceiLapAugBuild()`
#' @param split `.foceiAdjointSplit(ui, dir, sweep = TRUE)`
#' @param key cache key
#' @param eLines the lines of E (base equations, dosing modifiers, eta sensitivities, sigma)
#' @param icL initial-condition lines of E
#' @param outs named outputs (L, a_k, kappa)
#' @param wNames the weight parameters
#' @param sgSe,icSe sigma's equations and initial values by state (symengine)
#' @param cSe the censored density's arguments (symengine), or `NULL`
#' @param cAux the rows' endpoint code, transform and t df (`.foceiLapCensAuxExprs()`, as rxode2 text), or `NULL`
#'   when every endpoint is an untransformed Gaussian
#' @param doseDir a modeled dose quantity reads an estimated direction
#' @return the model list, or `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapSweepModel <- function(
  ui,
  s,
  split,
  key,
  eLines,
  icL,
  outs,
  wNames,
  sgSe,
  icSe,
  cSe = NULL,
  cAux = NULL,
  doseDir = FALSE
) {
  .st <- rxode2::rxStateOde(s)
  .eta <- split$dirs
  .dirs <- c(.eta, split$adjTheta)
  .dose <- grep("^\\s*(f|alag|lag|rate|dur)\\(", eLines, value = TRUE)
  # (the dose kinds alone: the multiplied states' names follow the ";")
  .kinds <- sub(";.*$", "", .foceiHessianSweepDoses(ui))
  if (doseDir) {
    # (the backward sweep refuses a lagged bolus and an infusion of an estimated fraction, in the FOCEi sweep as
    # well: declined here, with the reason)
    .dl <- .dose[Reduce(`|`, lapply(.dirs, function(.d) .foceiReads(.foceiUnbracket(.dose), .d)))]
    if (any(grepl("^\\s*(alag|lag)\\(", .dl))) {
      return(.foceiAnalyticNote("a lag time that reads an estimated direction is not covered"))
    }
    if (any(grepl("^\\s*f\\(", .dl)) && grepl("i", .kinds, fixed = TRUE)) {
      return(.foceiAnalyticNote("a bioavailability that reads an estimated direction on infusions is not covered"))
    }
    # (the backward sweep refuses every such subject; the FOCEi sweep serves them)
    if (any(grepl("^\\s*f\\(", .dl)) && grepl("s", .kinds, fixed = TRUE)) {
      return(.foceiAnalyticNote(
        "a bioavailability that reads an estimated direction with steady-state doses is not covered"
      ))
    }
  }
  # an event time that moves with a parameter is declined here as it is for the adjoint expansion; so is a lag or a
  # modeled rate or duration with an rxode2 whose engine has no one rule for every dosing record
  .why <- .foceiAdjointTable$text$mtime(list(facts = split$facts, mtime = as.character(s$..mtime)))
  if (is.null(.why) && !.foceiAdjointTanJump() && any(grepl("^\\s*(alag|lag|rate|dur)\\(", .dose))) {
    .why <- "a lag or a modeled rate or duration needs an rxode2 with one jump rule for every dosing record"
  }
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .sg <- paste0("rx_sg_", .st)
  # tangents of x and S: the thetas' first-order states and the eta x direction second-order states
  .t1 <- if (length(split$adjTheta)) .foceiDropSensFp(.nmRxSens(s, split$adjTheta)) else character(0)
  .t2 <- .foceiDropSensFp(.nmRxSens(s, .dirs, .eta, symmetric = !doseDir))
  .has <- sub(
    "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$",
    "\\1",
    grep("^\\s*d/dt\\(", c(.t1, .t2), value = TRUE)
  )
  .has <- c(.has, as.vector(outer(.st, .eta, function(.a, .b) paste0("rx__sens_", .a, "_BY_", .b, "__"))))
  .sym <- function(.n) {
    .n <- .n[.n %in% .has][1L]
    if (is.na(.n) || .n %in% s$..sensZero) symengine::S(0) else symengine::Symbol(.n)
  }
  .Dn <- function(.e, .v) symengine::D(.e, symengine::S(.v))
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  # the tangent of sigma along d: its equation differentiated along the tangents of (x, S, sigma) and d itself
  .tan <- function(.ex, .d) {
    .e <- .Dn(.ex, .d)
    for (.j in .st) {
      .e <- .e +
        .Dn(.ex, .j) * .sym(.sens(.j, .d)) +
        .Dn(.ex, paste0("rx_sg_", .j)) * symengine::Symbol(.sens(paste0("rx_sg_", .j), .d))
      for (.k in .eta) {
        if (!(.sens(.j, .k) %in% s$..sensZero)) {
          .e <- .e + .Dn(.ex, .sens(.j, .k)) * .sym(c(.sens(.j, .d, .k), .sens(.j, .k, .d)))
        }
      }
    }
    .toRx(.e)
  }
  .t3 <- unlist(lapply(.dirs, function(.d) {
    .ic <- vapply(icSe, function(.x) .toRx(.Dn(.x, .d)), "")
    c(
      sprintf("d/dt(%s)=%s", .sens(.sg, .d), vapply(sgSe, .tan, "", .d)),
      sprintf("%s(0)=%s", .sens(paste0("rx_sg_", names(icSe)), .d), .ic)[.ic != "0"]
    )
  }))
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  # a censored fit: the tangents of the censored density's arguments (their second derivatives in those arguments
  # are numbers of the observation, not of the model)
  .ctN <- as.vector(t(outer(seq_along(cSe), seq_along(.dirs), function(.j, .d) sprintf("rx_ct_%d_%d_", .j, .d))))
  .csL <- c(
    .csL,
    sprintf("%s=%s", .ctN, unlist(lapply(cSe, function(.g) vapply(.dirs, function(.d) .tan(.g, .d), ""))))[
      seq_along(.ctN)
    ]
  )
  if (length(cAux)) {
    .csL <- c(.csL, paste0(names(cAux), "=", cAux))
  }
  # this model sizes the solve pool when it has the most states: the pool's output row must hold the widest model's
  .pad <- max(0L, nlmixr2global$foceiPoolNlhs - length(outs) - length(.csL))
  .csL <- c(.csL, sprintf("rx_pad_%d_=0", seq_len(.pad)))
  .tail <- c(icL, paste0(names(outs), "=", outs), .csL)
  .lines <- c(eLines, .t1, .t2, .t3)
  if (doseDir) {
    # the solve's states: x, sigma, then per direction the tangent of x followed by that of sigma, then the second
    # order; rxode2's event jumps and the engine's z (the leading states) rest on this order
    .lines <- .foceiLapSweepOrder(
      c(eLines, .t1, .t3),
      .t2,
      c(.st, .sg, unlist(lapply(.dirs, function(.d) c(.sens(.st, .d), .sens(.sg, .d)))))
    )
    if (is.null(.lines)) {
      return(.foceiAnalyticNote("the sweep model's states of a modeled dose quantity are not in order"))
    }
  }
  .body <- .foceiUnbracket(paste(c(.lines, .tail), collapse = "\n"))
  # `pi` is the constant here too (as in the adjoint model below): rxode2 reads a bare `pi` as a parameter, which the
  # models the solve pool is ordered by do not have when their shared text already writes M_PI (a censored cauchy fit)
  .body <- .nlmixr2estModelPi(.body)
  .hs <- tryCatch(
    .foceiHessianSweepBody(
      .body,
      .st,
      .dirs,
      .dirs,
      list(),
      integer(0),
      .foceiHessianSweepDoses(ui),
      extra = .sg,
      outs = names(outs),
      extraTan = doseDir
    ),
    error = function(e) NULL
  )
  if (is.null(.hs)) {
    return(.foceiAnalyticNote(
      if (doseDir && grepl("2|si", .kinds)) {
        "a dosing modifier that reads an estimated direction with steady-state infusions or ss = 2 doses is not covered"
      } else {
        "the sweep model's companion did not build"
      }
    ))
  }
  .modTxt <- .body
  if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
    .modTxt <- tryCatch(
      rxode2::rxOptExpr(.modTxt, "Laplace sweep model", parallel = .optExprCores(ui)),
      error = function(e) .modTxt
    )
  }
  .param <- .foceiUnbracket(.uiGetThetaEtaParams(ui, TRUE))
  .cmtPre <- .addPreModelLines(ui$foceiCmtPreModel, ui$interpLinesStr, .foceiUnbracket(.mtimeLinesStr(s)))
  .modTxt <- .foceiPoolParamLine(
    paste(c(.param, .cmtPre, .modTxt, .foceiToCmtLinesAndDvid(ui)), collapse = "\n"),
    wNames
  )
  .augMod <- .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuterSweep", eventSens = "jump", ui = ui))
  .mv <- rxode2::rxModelVars(.augMod)
  if (!identical(utils::tail(.mv$params, length(wNames)), wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .at <- function(.n) .mv$lhs[match(.n[1L], .mv$lhs) - 1L + seq_along(.n)]
  if (
    length(cSe) &&
      !(identical(.at(names(cSe)), names(cSe)) &&
        identical(.at(.ctN), .ctN) &&
        (!length(cAux) || identical(.at(names(cAux)), names(cAux))))
  ) {
    return(.foceiAnalyticNote("the censoring outputs of the sweep model are not in order"))
  }
  # rxode2's event jumps address x and sigma as the base states (their order is checked with the companion)
  if (doseDir && !identical(as.integer(.augMod$eventSensInfo$map$nState), 2L * length(.st))) {
    return(.foceiAnalyticNote("the sweep model of a modeled dose quantity has an unexpected event layout"))
  }
  .P0 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)[0L, , drop = FALSE]
  list(
    augMod = .augMod,
    dirs = .eta,
    ndir = length(.eta),
    fDirs = .eta,
    st = .st,
    P2 = .P0,
    P2r = .P0,
    hasRvar = FALSE,
    sigTh = integer(0),
    hasTrans = FALSE,
    cols = .foceiAnalyticCols(.eta, .eta, .P0, .P0, integer(0)),
    key = key,
    hs = .hs,
    lap = list(
      lsKap = match("rx_lkap_", .mv$lhs) - 1L,
      lsCens = if (length(cSe)) match("rx_cf_", .mv$lhs) - 1L else -1L,
      lsCt = if (length(cSe)) match(.ctN[1L], .mv$lhs) - 1L else -1L,
      lsAux = if (length(cAux)) match(names(cAux)[1L], .mv$lhs) - 1L else -1L,
      lsType = split$type,
      lsSrc = split$src,
      lsScale = ifelse(split$type == 2L, match(sprintf("rx_cs_%d_", seq_along(split$type)), .mv$lhs), 0L) - 1L
    ),
    text = .modTxt
  )
}

#' The sweep Hessian's own model, or `NULL` (the sweep runs on the gradient's model, or not at all)
#'
#' An ll() / est = "laplace" fit sweeps the contracted model of its own.  The adjoint gradient's model of a FOCE /
#' FOCEI fit carries the eta directions only, so its sweep runs on the forward model of the minimal second-order grid.
#' Built once with the fit's models (bundle entry `outerSweep`) when `.foceiHessianSweepPlan()` asks for it and
#' names no reason against it; a refusal is said once.
#' @export
rxUiGet.foceiOuterSweep <- function(x, ..., noGradient = NULL) {
  .ui <- x[[1]]
  .caller <- .analyticGradCaller(.ui)
  if (is.na(.caller)) {
    return(NULL)
  }
  .ll <- .foceiLLGradInScope(.ui, .caller)
  .dir <- if (.ll) .foceiOuterDirsLL(.ui) else .foceiOuterDirSet(.ui, .caller)
  .plan <- .foceiHessianSweepPlan(.ui, .caller, if (.ll) .dir)
  if (!.plan$ask || (!.ll && (is.null(.dir) || is.null(.foceiAdjointSplit(.ui, .dir))))) {
    return(NULL)
  }
  .why <- .plan$why
  .am <- .split <- NULL
  if (is.null(.why) && .ll) {
    .split <- .foceiAdjointSplit(.ui, .dir, sweep = TRUE)
    .why <- if (is.null(.split)) .foceiAdjointWhy$split
  } else if (is.null(.why) && (length(.dir$covScaled) > 0L || as.integer(rxode2::rxGetControl(.ui, "nAGQ", 1L)) > 1L)) {
    .why <- "a covariate coefficient in closed form or adaptive quadrature is not covered with adjointGrad"
  }
  if (is.null(.why) && (!.ll || !is.null(.split))) {
    .am <- if (.ll) {
      .foceiLapAugModel(.ui, .dir, .split, sweep = TRUE)
    } else {
      .foceiAnalyticAugModelDirs(.ui, .dir$dirs, minimal = TRUE)
    }
    .why <- if (is.null(.am$hs)) {
      if (.ll) .foceiAnalyticWhy$detail else "the sweep model did not build"
    } else if (is.null(.foceiHessianSweepSetup(.am))) {
      "the sweep model's companion did not load"
    }
  }
  # the sweep is taken with the analytic gradient: a model it covers has no matrix without one
  if (is.null(.why) && !is.null(noGradient)) {
    .why <- paste("the analytic outer gradient's model did not build:", .foceiAnalyticOneLine(noGradient))
  }
  if (!is.null(.why)) {
    if (.ll) {
      .foceiHessianSweepSay(.ui, .why, "the quasi-Newton approximation")
    } else {
      # (with the option set the fit starts again without the adjoint, on the exact Hessian: rxUiGet.focei())
      .foceiHessianSweepSay(
        .ui,
        .why,
        if (.foceiOuterAutoTrust(.ui)) {
          "the BFGS update"
        } else {
          "the exact Hessian from finite-differenced third-order sensitivities"
        }
      )
    }
    return(NULL)
  }
  .am
}
attr(rxUiGet.foceiOuterSweep, "rstudio") <- emptyenv()

#' The part of the pooled gradient setup of a sweep model of its own (`rxUiGet.foceiOuterSweep()`)
#' @param fm the fit's model bundle, as loaded (reading `ui$foceiModel` here would load every model of the bundle
#'   again, and the last one loaded owns rxode2's event-sensitivity shape: with steady-state doses the inner
#'   solves then run under the sweep model's)
#' @param ui model UI
#' @param sgK the kernel's sigma names
#' @return list for the C++ loader (the sweep tables, `hsCols`, and `hsSigCol` or the ll() fit's columns), or NULL
#' @noRd
.foceiSweepOwnSetup <- function(fm, ui, sgK) {
  if (!inherits(fm$outerSweep, "rxode2") || is.null(fm$outerSweepMeta)) {
    return(NULL)
  }
  .am <- c(list(augMod = fm$outerSweep, comp = fm$outerSweepComp), fm$outerSweepMeta)
  .hs <- .foceiHessianSweepSetup(.am)
  .sig <- match(ui$iniDf$ntheta[match(sgK, ui$iniDf$name)], .am$sigTh)
  if (is.null(.hs) || (is.null(.am$lap) && anyNA(.sig))) {
    return(NULL)
  }
  c(.hs, list(hsCols = .vaeOuterCols(.am)), if (is.null(.am$lap)) list(hsSigCol = as.integer(.sig)) else .am$lap)
}

#' The symbols of the estimated thetas (`THETA_<n>_`): a censored endpoint's transform or df that reads one moves
#' @param ui model UI
#' @return character
#' @noRd
.foceiLapEstThetas <- function(ui) {
  .ie <- ui$iniDf
  .n <- .ie$ntheta[!is.na(.ie$ntheta) & !.ie$fix]
  sprintf("THETA_%d_", .n)
}
