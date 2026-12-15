test_that("the bracket rewrite leaves texts without a bracket alone", {
  expect_identical(nlmixr2est:::.foceiUnbracket("a+b"), "a+b")
  expect_identical(
    nlmixr2est:::.foceiUnbracket(c(x = "THETA[1]*ETA[2]", y = "k")),
    c(x = "THETA_1_*ETA_2_", y = "k")
  )
  expect_identical(nlmixr2est:::.foceiUnbracket(character(0)), character(0))
})

test_that("the parameters of a model text are those rxode2 reads", {
  .txt <- paste(
    c(
      "k=exp(THETA_1_+ETA_1_)",
      "d/dt(a)=-k*a",
      "a(0)=D0",
      "rx_x~k+THETA_2_",
      "f(a)=F1",
      "rx_y_=rx_x+a"
    ),
    collapse = "\n"
  )
  expect_setequal(nlmixr2est:::.foceiTextParams(.txt), rxode2::rxModelVars(.txt)$params)
})

test_that("a model function is evaluated without the JIT and the level comes back", {
  .jit <- compiler::enableJIT(-1L)
  .in <- nlmixr2est:::.nmWithoutJit(compiler::enableJIT(-1L))
  expect_identical(.in, 0L)
  expect_identical(compiler::enableJIT(-1L), .jit)
})

test_that(".foceiOuterDirs is kept per fit and follows the model", {
  skip_on_cran()
  .one <- function() {
    ini({
      tka <- log(1)
      tcl <- log(2)
      tv <- log(10)
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl/v * central
      cp <- central/v
      cp ~ add(add.sd)
    })
  }
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.one))
  .d1 <- nlmixr2est:::.foceiOuterDirs(.ui, "focei")
  .d2 <- nlmixr2est:::.foceiOuterDirs(.ui, "focei")
  expect_false(is.null(.d1))
  expect_identical(.d1, .d2)
  expect_true(is.list(get0(".nmOuterDirsCache", envir = .ui, inherits = FALSE)))
  # another caller gets its own answer, and the first stays
  .d3 <- nlmixr2est:::.foceiOuterDirs(.ui, "vae")
  expect_identical(nlmixr2est:::.foceiOuterDirs(.ui, "focei"), .d1)
  expect_identical(.d3, nlmixr2est:::.foceiOuterDirsBuild(.ui, "vae"))
})
