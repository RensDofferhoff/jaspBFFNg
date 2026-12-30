#' Module descriptor for `jaspBFFNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspBFFNg",
  version  = "0.1.0",
  analyses = list(
    bffOneSampleZTest          = bffOneSampleZTest,
    bffIndependentSamplesZTest = bffIndependentSamplesZTest,
    bffOneSampleTTest          = bffOneSampleTTest,
    bffIndependentSamplesTTest = bffIndependentSamplesTTest,
    bffANOVA                   = bffANOVA,
    bffChi2                    = bffChi2
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
