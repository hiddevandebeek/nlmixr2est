nmTest({
  # `if (WT > 70) WT <- 70` with WT in the data against the same model with a new name
  .mk <- function(first, w, eta = TRUE) {
    eval(parse(
      text = paste0(
        "function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45\n",
        if (eta) "eta.cl ~ 0.1\n",
        "add.sd <- 0.7
        })
        model({\n",
        first,
        "
          ka <- exp(tka)
          cl <- exp(tcl",
        if (eta) " + eta.cl",
        ") * ",
        w,
        " / 70
          v <- exp(tv) * ",
        w,
        " / 70
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }"
      )
    ))
  }
  .models <- list(
    cap = list("if (WT > 70) {WT <- 70}", "w <- WT\nif (WT > 70) {w <- 70}"),
    both = list(
      "if (WT > 70) {WT <- WT * 0.9} else {WT <- WT * 1.1}",
      "if (WT > 70) {w <- WT * 0.9} else {w <- WT * 1.1}"
    ),
    twice = list("WT <- WT / 2\nWT <- WT * 3", "w0 <- WT / 2\nw <- w0 * 3")
  )
  .objf <- function(first, w, est, control) {
    .fit <- suppressMessages(suppressWarnings(nlmixr2(.mk(first, w, est != "nlm"), nlmixr2data::theo_sd, est, control)))
    expect_false(any(grepl("not used, since", .fit$runInfo)))
    .fit$objf
  }
  .control <- list(
    focei = foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", calcTables = FALSE),
    saem = saemControl(print = 0, nBurn = 5, nEm = 5, seed = 1, calcTables = FALSE),
    nlm = nlmControl(print = 0, iterlim = 1, covMethod = "", calcTables = FALSE)
  )

  test_that("a data column that the model assigns again starts from the data (rxode2#3212)", {
    skip_if_not(exists(".rxDeclareInputs", envir = asNamespace("rxode2"), inherits = FALSE))
    for (.est in names(.control)) {
      for (.n in names(.models)) {
        .m <- .models[[.n]]
        expect_equal(
          .objf(.m[[1]], "WT", .est, .control[[.est]]),
          .objf(.m[[2]], "w", .est, .control[[.est]]),
          tolerance = 1e-5,
          info = paste(.est, .n)
        )
      }
    }
    .ui <- .preProcessDeclareInputs(rxode2::rxode2(.mk(.models$cap[[1]], "WT")), "focei", nlmixr2data::theo_sd, NULL)$ui
    expect_equal(.ui$covariates, "WT")
    # no such column: the model is not changed
    .ui <- rxode2::rxode2(.mk("", "WT"))
    expect_identical(.preProcessDeclareInputs(.ui, "focei", nlmixr2data::theo_sd, NULL)$ui, .ui)
  })
})
