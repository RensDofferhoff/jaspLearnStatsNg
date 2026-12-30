#' Module descriptor for `jaspLearnStatsNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspLearnStatsNg",
  version  = "0.1.0",
  analyses = list(
    LSTnormDist            = LSTnormDist,
    LSTbinomDist           = LSTbinomDist,
    LSTcentralLimitTheorem = LSTcentralLimitTheorem,
    LSTstandardError       = LSTstandardError,
    LSTdescriptives        = LSTdescriptives,
    LSTsampleVariability   = LSTsampleVariability,
    pValues                = pValues,
    LSTconfidenceIntervals = LSTconfidenceIntervals,
    LSeffectSizes          = LSeffectSizes,
    LSTdecisionTree        = LSTdecisionTree
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
