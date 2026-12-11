# The omega start (R/focei.R .foceiOmegaSetup) comes from the closed-form map, not from rxode2's handle:
# the same starting thetas as rxode2 where it can parameterize, and fits that rxode2 cannot start.
skip_if_not_installed("rxode2")
skip_if_not_installed("lotri")
nmTest({
  test_that("the start thetas and parameter codes are bit-identical to rxode2's", {
    set.seed(3)
    spd <- function(m) crossprod(matrix(rnorm(m * m), m)) / m + diag(0.3, m)
    .b <- spd(2)
    .cases <- list(
      full1 = list(spd(1), NULL),
      full4 = list(spd(4), NULL),
      diag = list(diag(c(0.4, 0.2, 0.1)), NULL),
      blocks = list(lotri::lotriMat(list(spd(2), matrix(0.3), spd(3))), NULL),
      same = list(lotri::lotriMat(list(matrix(0.3), .b, .b)), c(0L, 0L, 0L, 2L, 3L))
    )
    for (.n in names(.cases)) {
      for (.xf in c("sqrt", "log", "identity")) {
        .r <- try(
          suppressMessages(rxode2::rxSymInvCholCreate(.cases[[.n]][[1]], .xf, same = .cases[[.n]][[2]])),
          silent = TRUE
        )
        if (inherits(.r, "try-error")) {
          next # rxode2 cannot parameterize a dense block with this transformation
        }
        .o <- .foceiOmegaSetup(.cases[[.n]][[1]], .xf, .cases[[.n]][[2]])$rxInv
        .x <- tryCatch(as.integer(.r$xType), error = function(e) NULL)
        expect_identical(.o$theta, as.numeric(.r$theta), info = paste(.n, .xf))
        expect_identical(.o$theta.diag, .o$xType != 5L, info = paste(.n, .xf))
        if (!is.null(.x)) {
          expect_identical(.o$xType, .x[seq_along(.o$theta)], info = paste(.n, .xf))
        }
      }
    }
  })

  .objf <- function(ui, data, xf, iter = 0L, ...) {
    suppressWarnings(nlmixr2(
      ui,
      data,
      "focei",
      foceiControl(
        diagXform = xf,
        maxOuterIterations = iter,
        maxInnerIterations = 100L,
        covMethod = "",
        calcTables = FALSE,
        print = 0L,
        ...
      )
    ))
  }

  test_that("a full block fits with the log and identity transformations", {
    .f <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka + eta.cl + eta.v ~ c(0.4, 0.05, 0.2, 0.02, 0.03, 0.1)
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .ref <- .objf(.f, nlmixr2data::theo_sd, "sqrt")
    for (.xf in c("log", "identity")) {
      .fit <- .objf(.f, nlmixr2data::theo_sd, .xf)
      expect_equal(.fit$objf, .ref$objf, tolerance = 1e-8, info = .xf)
      expect_equal(.fit$omega, .ref$omega, tolerance = 1e-8, info = .xf)
      .fit <- .objf(.f, nlmixr2data::theo_sd, .xf, iter = 3L)
      expect_true(is.finite(.fit$objf), info = .xf)
      expect_equal(dim(.fit$omega), c(3L, 3L))
    }
  })

  test_that("a full block of 13 etas fits (rxode2's own limit is 12)", {
    .n <- 13L
    .eta <- paste0("eta", seq_len(.n))
    .lt <- 0.25 * diag(.n) + 0.01 * (1 - diag(.n))
    .f <- eval(parse(
      text = sprintf(
        "function() {
        ini({ tb <- 1; add.sd <- 0.5; %s ~ c(%s) })
        model({ mu <- tb + %s; mu ~ add(add.sd) })
      }",
        paste(.eta, collapse = " + "),
        paste(.lt[lower.tri(.lt, TRUE)], collapse = ", "),
        paste0(.eta, " * x", seq_len(.n), collapse = " + ")
      )
    ))
    set.seed(11)
    .id <- rep(1:5, each = 2 * .n)
    .k <- rep(seq_len(.n), times = 10)
    .x <- 1 * outer(.k, seq_len(.n), "==")
    colnames(.x) <- paste0("x", seq_len(.n))
    .d <- data.frame(ID = .id, TIME = rep(seq_len(2 * .n), 5), DV = rnorm(length(.id), 1, 0.6), .x)
    .t <- system.time(.ref <- .objf(.f, .d, "sqrt"))[["elapsed"]]
    expect_lt(.t, 30)
    expect_equal(dim(.ref$omega), c(.n, .n))
    for (.xf in c("log", "identity")) {
      expect_equal(.objf(.f, .d, .xf)$objf, .ref$objf, tolerance = 1e-6, info = .xf)
    }
    .fit <- .objf(.f, .d, "log", iter = 2L)
    expect_true(is.finite(.fit$objf))
  })
})
