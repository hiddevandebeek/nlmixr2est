nmTest({
  # .foceiReadsOnly(): is every parameter a generated text can read in a given set, without parsing the text
  .txt <- paste(
    "param(THETA_1_, ETA_1_, WT)",
    "cmt(depot)",
    "rx_expr_1~exp(THETA_1_+ETA_1_)*(WT/70)^0.75",
    "d/dt(depot)=-rx_expr_1*depot+1e-05*t",
    "d/dt(rx__sens_depot_BY_ETA_1___)=-rx_expr_1*(depot+rx__sens_depot_BY_ETA_1___)",
    "rx_pred_=depot*2.5E+3+(depot>0)*M_PI-0.5*log(M_2PI)",
    "cmt(cp)",
    "dvid(2)",
    sep = "\n"
  )
  .par <- c("THETA_1_", "ETA_1_", "WT")
  test_that("a text that reads the given parameters only is recognized", {
    expect_true(.foceiReadsOnly(.txt, .par))
    expect_true(all(rxode2::rxModelVars(.txt)$params %in% .par))
  })
  test_that("any other name is left to the parser", {
    expect_false(.foceiReadsOnly(.txt, .par[-3]))
    expect_false(.foceiReadsOnly(paste0(.txt, "\nrx_r_=DV^2"), .par))
    expect_false(.foceiReadsOnly(paste0(.txt, "\ncp=depot\nrx_r_=cp"), .par))
    expect_false(.foceiReadsOnly(paste0(.txt, "\nif (SEX==\"a b\") {\nrx_r_=1\n}"), c(.par, "SEX")))
  })
  test_that("the parameter line is the one the parser gives", {
    .old <- nlmixr2global$foceiPoolParams
    on.exit(nlmixr2global$foceiPoolParams <- .old)
    nlmixr2global$foceiPoolParams <- c("THETA[1]", "ETA[1]", "DV", "WT")
    .scan <- .foceiPoolParamLine(.txt)
    expect_match(.scan, "^param\\(THETA_1_, ETA_1_, DV, WT\\)\n")
    local_mocked_bindings(.foceiReadsOnly = function(...) FALSE)
    expect_identical(.foceiPoolParamLine(.txt), .scan)
  })
})
