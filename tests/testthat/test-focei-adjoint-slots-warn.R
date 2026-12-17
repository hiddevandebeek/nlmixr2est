nmTest({
  # adjointGrad = TRUE on an rxode2 without the discrete-adjoint pointer-table slots: one warning per session
  # naming the slots (the fit itself runs the forward gradient)
  .full <- c(
    adjLayout = TRUE,
    adjLayoutSwap = TRUE,
    adjSeedKSet = TRUE,
    adjPairSet = TRUE,
    adjJacSet = TRUE,
    adjJac2Set = TRUE
  )
  test_that("missing adjoint slots warn once and are named", {
    .env <- nlmixr2est:::.foceiAdjointWarned
    .old <- .env$slots
    on.exit(.env$slots <- .old)
    .env$slots <- NULL
    testthat::local_mocked_bindings(
      .rxode2Optional = function() replace(.full, c("adjJacSet", "adjJac2Set"), FALSE),
      .package = "nlmixr2est"
    )
    expect_identical(nlmixr2est:::.foceiAdjointMissingSlots(), c("adjJacSet", "adjJac2Set"))
    expect_false(nlmixr2est:::.foceiAdjointRxOk())
    expect_warning(.r <- nlmixr2est:::.foceiAdjointWarnMissingSlots(), "adjJacSet, adjJac2Set")
    expect_true(.r)
    expect_warning(.r <- nlmixr2est:::.foceiAdjointWarnMissingSlots(), NA)
    expect_false(.r)
  })
  test_that("no warning when the slots are there", {
    .env <- nlmixr2est:::.foceiAdjointWarned
    .old <- .env$slots
    on.exit(.env$slots <- .old)
    .env$slots <- NULL
    testthat::local_mocked_bindings(.rxode2Optional = function() .full, .package = "nlmixr2est")
    expect_identical(nlmixr2est:::.foceiAdjointMissingSlots(), character(0))
    expect_warning(nlmixr2est:::.foceiAdjointWarnMissingSlots(), NA)
  })
})
