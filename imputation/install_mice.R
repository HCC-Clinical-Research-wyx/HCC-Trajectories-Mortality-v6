# Optional installation. This file is the only network-enabled step in this module.
# It never accesses any clinical input. Explicitly choose a dedicated R library.
lib <- Sys.getenv("HCC_R_LIB")
if (!nzchar(lib)) stop("Set HCC_R_LIB to a dedicated library before running the installer.")
dir.create(lib,recursive=TRUE,showWarnings=FALSE)
lib <- normalizePath(lib,mustWork=TRUE)
.libPaths(c(lib,.libPaths()))
if (!"sha256sum" %in% getNamespaceExports("tools"))
  stop("Use R 4.6+ for SHA-256 verification or install the pinned package manually.")
options(timeout=180,repos=c(CRAN="https://cloud.r-project.org"))
pkg <- "mice"
needed <- c("broom","dplyr","generics","Rcpp","rlang","tidyr","cpp11","lattice")
windows <- .Platform$OS.type=="windows"
use_source <- !windows || identical(Sys.getenv("MICE_INSTALL_SOURCE","0"),"1")
if(!use_source && !identical(R.version$arch,"x86_64")) stop("Set MICE_INSTALL_SOURCE=1 on this architecture.")
if (file.exists(file.path(lib,pkg,"DESCRIPTION"))) {
  current <- packageVersion(pkg, lib.loc=lib)
  if (current!="3.15.0") stop("Choose a separate library for mice 3.15.0.")
}
deps <- setdiff(needed,rownames(installed.packages()))
if (length(deps)) install.packages(deps,lib=lib,dependencies=NA)
if (!file.exists(file.path(lib,pkg,"DESCRIPTION"))) {
  if (use_source) {
    url <- "https://cran.r-project.org/src/contrib/Archive/mice/mice_3.15.0.tar.gz"
    sha <- "3d64dd260e3dce9c4c2f7be8c99f3063769df9ccfd3a0fc827c2de0ac842e87b"
    type <- "source"
  } else {
    url <- "https://packagemanager.posit.co/cran/2023-01-18/bin/windows/contrib/4.2/mice_3.15.0.zip"
    sha <- "4a869c0eca13591fae3971c7db72492f8119661949d3037e07be6a74f8cdb126"
    type <- "win.binary"
  }
  download <- file.path(tempdir(),basename(url))
  download.file(url,download,mode="wb")
  stopifnot(unname(tools::sha256sum(download))==sha)
  install.packages(download,lib=lib,repos=NULL,type=type)
}
stopifnot(requireNamespace("mice",quietly=TRUE),packageVersion("mice")=="3.15.0")
message("mice 3.15.0 is available.")

