#' A data column that the model also assigns is an input of the model
#'
#' `if (WT > 70) WT <- 70`: the models an estimation generates get only the
#' covariates of the ui, so the ui says with `param(WT)` that `WT` is one.
#' Without a column `WT` it keeps its value from record to record.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the ui (possibly modified)
#' @noRd
.preProcessDeclareInputs <- function(ui, est, data, control) {
  if (!is.data.frame(data) || !exists(".rxDeclareInputs", envir = asNamespace("rxode2"), inherits = FALSE)) {
    return(list(ui = ui))
  }
  list(ui = utils::getFromNamespace(".rxDeclareInputs", "rxode2")(ui, names(data)))
}
preProcessHooksAdd(".preProcessDeclareInputs", .preProcessDeclareInputs)
