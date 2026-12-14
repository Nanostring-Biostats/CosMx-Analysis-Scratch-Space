.onAttach <- function(libname, pkgname) {
  blas <- extSoftVersion()[["BLAS"]]
  if (!grepl("openblas|mkl|accelerate|blis", blas, ignore.case = TRUE)) {
    packageStartupMessage(
      "HieraType: non-optimized BLAS detected (", blas, ").\n",
      "  Large datasets may run 10-100x slower than expected.\n",
      "  Install OpenBLAS and relink R:\n",
      "    Ubuntu/Debian: sudo apt-get install libopenblas-dev\n",
      "    macOS:         brew install openblas\n",
      "  Then verify with: extSoftVersion()[['BLAS']]"
    )
  }
}
