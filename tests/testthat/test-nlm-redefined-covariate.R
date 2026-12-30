nmTest({
  # The gradient model wrote `WT=WT/70` ahead of the equations that read the
  # covariate itself, so nlm() and nlminb() fitted another model
  test_that("nlm family: a redefined covariate gives the fit of a renamed one", {
    .mod <- function(line, w) {
      eval(str2lang(paste0(
        "function() {\n ini({\n tka <- 0.45\n tcl <- 1\n tv <- 3.45\n add.sd <- 0.7\n })\n",
        " model({\n ",
        line,
        "\n ka <- exp(tka)\n cl <- exp(tcl) * ",
        w,
        "^0.75\n v <- exp(tv) * ",
        w,
        "\n d/dt(depot) <- -ka * depot\n d/dt(center) <- ka * depot - cl / v * center\n",
        " cp <- center / v\n cp ~ add(add.sd)\n })\n}"
      )))
    }
    .fit <- function(line, w, est, ctl) {
      suppressMessages(nlmixr2(.mod(line, w), nlmixr2data::theo_sd, est, ctl))
    }
    for (.e in list(list("nlm", nlmControl(print = 0L)), list("nlminb", nlminbControl(print = 0L)))) {
      .a <- .fit("WT <- WT / 70", "WT", .e[[1]], .e[[2]])
      .b <- .fit("size <- WT / 70", "size", .e[[1]], .e[[2]])
      expect_equal(.a$theta, .b$theta, tolerance = 1e-4, info = .e[[1]])
      expect_equal(.a$objf, .b$objf, tolerance = 1e-6, info = .e[[1]])
    }
  })
})
