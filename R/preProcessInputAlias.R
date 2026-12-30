#' A data column that the model also assigns starts from the data
#'
#' `if (WT > 70) WT <- 70`: the models an estimation generates write their lines
#' in another order, so the value in the data gets a name of its own there.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the ui (possibly modified)
#' @noRd
.preProcessInputAlias <- function(ui, est, data, control) {
  if (!is.data.frame(data) || !exists(".rxInputAliasUi", envir = asNamespace("rxode2"), inherits = FALSE)) {
    return(list(ui = ui))
  }
  list(ui = utils::getFromNamespace(".rxInputAliasUi", "rxode2")(ui, names(data)))
}
preProcessHooksAdd(".preProcessInputAlias", .preProcessInputAlias)
