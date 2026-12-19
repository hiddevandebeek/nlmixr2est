test_that("sigdig-derived tolerances floor sigdig at 2", {
  expect_equal(.sigdigTol(1), 2)
  expect_equal(.sigdigTol(3), 3)
  expect_true(is.na(.sigdigTol(NA_real_)))
  expect_null(.sigdigTol(NULL))
  expect_equal(.sigdigOptTol(1), 1e-2)
  expect_equal(.sigdigScale(1e-5, 1), .sigdigScale(1e-5, 2))
  expect_equal(.sigdigFactr(1), .sigdigFactr(2))
  .rx <- .rxControlScaleSigdig(rxode2::rxControl(), 1)
  expect_equal(max(.rx$rtol), 1e-4)
  expect_equal(max(.rx$atol), 1e-6)
})

test_that("foceiControl() solves and optimizes a small sigdig as sigdig = 2", {
  .c1 <- foceiControl(sigdig = 1)
  .c2 <- foceiControl(sigdig = 2)
  for (.v in c("epsilon", "abstol", "reltol", "rhoend", "boundTol", "lbfgsFactr", "rel.tol", "x.tol")) {
    expect_equal(.c1[[.v]], .c2[[.v]], info = .v)
  }
  expect_equal(max(.c1$rxControl$rtol), 1e-4)
  # the stored sigdig is what was asked for
  expect_equal(.c1$sigdig, 1)
})

test_that("trustControl() derives fterm from the floored sigdig", {
  expect_equal(trustControl(sigdig = 1)$fterm, trustControl(sigdig = 2)$fterm)
})

test_that("an explicit tighter atol/rtol also tightens the sensitivity tolerances", {
  # default: the sigdig rule, unchanged
  .d <- .rxControlScaleSigdig(rxode2::rxControl(), 3)
  expect_equal(.d$atolSens, .d$atol[1])
  expect_equal(.d$rtolSens, .d$rtol[1])
  # the user's tighter tolerance reaches the sensitivity (and adjoint companion) states
  .u <- c("atol", "rtol")
  .x <- .rxControlScaleSigdig(do.call(rxode2::rxControl, list(atol = 1e-12, rtol = 1e-11)), 3, skip = .u)
  expect_equal(.x$atolSens, 1e-12)
  expect_equal(.x$rtolSens, 1e-11)
  # a looser one does not loosen them
  .l <- .rxControlScaleSigdig(do.call(rxode2::rxControl, list(atol = 1e-3, rtol = 1e-2)), 3, skip = .u)
  expect_equal(.l$atolSens, 1e-8)
  expect_equal(.l$rtolSens, 1e-6)
  # an explicit atolSens/rtolSens still wins
  .y <- .rxControlScaleSigdig(
    do.call(rxode2::rxControl, list(atol = 1e-12, rtol = 1e-11, atolSens = 1e-9, rtolSens = 1e-8)),
    3, skip = c(.u, "atolSens", "rtolSens")
  )
  expect_equal(.y$atolSens, 1e-9)
  expect_equal(.y$rtolSens, 1e-8)
})

test_that("a ready-made rxControl keeps a changed sensitivity tolerance and tightens rxode2's default", {
  .x <- .rxControlSensTight(rxode2::rxControl(atol = 1e-12, rtol = 1e-11))
  expect_equal(c(.x$atolSens, .x$rtolSens), c(1e-12, 1e-11))
  .y <- .rxControlSensTight(rxode2::rxControl(atol = 1e-12, rtol = 1e-11, atolSens = 1e-9, rtolSens = 1e-9))
  expect_equal(c(.y$atolSens, .y$rtolSens), c(1e-9, 1e-9))
  .z <- .rxControlSensTight(rxode2::rxControl())
  expect_equal(c(.z$atolSens, .z$rtolSens), c(1e-8, 1e-6))
})
