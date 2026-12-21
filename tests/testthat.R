library(testthat)

# Skip non-Darwin aarch64 builds in R-universe tests
torch_supported <- !(R.version$arch == "aarch64" && Sys.info()[["sysname"]] != "Darwin")
if (torch_supported &&
    nzchar(system.file(package = "torch"))) {
  system2(
    file.path(R.home("bin"), "Rscript"),
    c("-e", shQuote("if (!torch::torch_is_installed()) torch::install_torch()"))
  )
}

# Install SimpleITK
if (!requireNamespace("SimpleITK", quietly = TRUE) &&
    requireNamespace("SimpleITK.foyer", quietly = TRUE)) {
  # the binary is ~40 MB, the default download timeout is 60 s
  op <- options(timeout = max(600, getOption("timeout")))
  tryCatch(
    SimpleITK.foyer::install_simpleitk(),
    error = function(e) message("SimpleITK could not be installed: ", conditionMessage(e)),
    finally = options(op)
  )
}

library(Rmonia)
test_check("Rmonia")
