nmTest({
  test_that("rxSolve() of a fit whose linCmt() became ODEs reads numbered compartments", {
    skip_if_not(exists(".rxFitUserCmt", envir = asNamespace("rxode2")))
    .mod <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tq <- 0
        tvp <- 3
        tdur <- 0
        a <- 0.7
        b <- 0.7
        eta.cl ~ 0.1
        eta.d ~ 0.05
      })
      model({
        ka <- 1.5
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        q <- exp(tq)
        vp <- exp(tvp)
        dur(central) <- exp(tdur + eta.d)
        cp <- linCmt()
        cq <- cp / 2
        cp ~ add(a)
        cq ~ add(b)
      })
    }
    .th <- nlmixr2data::theo_sd
    .base <- data.frame(id = .th$ID, time = .th$TIME, amt = .th$AMT, evid = as.integer(.th$AMT > 0), dv = .th$DV)
    .dose <- .base[.base$evid == 1, ]
    .dose$cmt <- "central"
    .dose$rate <- -2
    .obs <- .base[.base$evid == 0, ]
    .obs$rate <- 0
    .d <- rbind(
      .dose,
      do.call(
        rbind,
        lapply(c("cp", "cq"), function(.e) {
          .obs$cmt <- .e
          .obs
        })
      )
    )
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .fit <- .nlmixr(.mod, .d, "focei", foceiControl(print = 0L, maxOuterIterations = 0L, covMethod = ""))
    # dur() with an eta is solved as ODEs, which have peripheral1 ahead of the endpoints
    expect_false(is.null(.fit$ui$meta$linCmtCmt))
    .named <- .d[.d$id == 1, ]
    # the numbers of the model as written
    .numbered <- .named
    .numbered$cmt <- unname(c(central = 2, cp = 3, cq = 4)[.named$cmt])
    .a <- rxode2::rxWithSeed(3, as.data.frame(rxode2::rxSolve(.fit, .named, returnType = "data.frame")))
    .b <- rxode2::rxWithSeed(3, as.data.frame(rxode2::rxSolve(.fit, .numbered, returnType = "data.frame")))
    expect_equal(.b$ipredSim, .a$ipredSim)
  })
})
