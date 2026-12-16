// Query / set the number of BLAS threads at runtime, without linking against a specific BLAS.
// The thread-control functions are looked up in the already-loaded process image, so this works
// for whichever BLAS R was linked with.  BLAS libraries without such an API (reference BLAS,
// Accelerate), and Windows, get -1 and no change.
// Note: deliberately does not include Eigen headers (a second Eigen translation unit in this DLL
// previously caused the linker to drop the vectorized GEMM kernels used by chunked_crossprod.cpp).
#include <Rcpp.h>
#ifndef _WIN32
#include <dlfcn.h>
#endif

namespace {

typedef int  (*blas_get_fn)(void);
typedef void (*blas_set_fn)(int);

struct BlasThreadApi {
  const char* get;
  const char* set;
};

const BlasThreadApi blas_apis[] = {
  {"openblas_get_num_threads",  "openblas_set_num_threads"},
  {"flexiblas_get_num_threads", "flexiblas_set_num_threads"},
  {"MKL_Get_Max_Threads",       "MKL_Set_Num_Threads"}
};

void* find_symbol(const char* name) {
#ifdef _WIN32
  return NULL;
#else
  return dlsym(RTLD_DEFAULT, name);
#endif
}

}

// Current number of BLAS threads, or -1 if the BLAS has no thread API.
// [[Rcpp::export]]
int blas_get_threads() {
  for (const BlasThreadApi& api : blas_apis) {
    blas_get_fn get = (blas_get_fn) find_symbol(api.get);
    if (get) return get();
  }
  return -1;
}

// Set the number of BLAS threads; returns the resulting count, or -1 if not supported.
// [[Rcpp::export]]
int blas_set_threads(int n) {
  for (const BlasThreadApi& api : blas_apis) {
    blas_get_fn get = (blas_get_fn) find_symbol(api.get);
    blas_set_fn set = (blas_set_fn) find_symbol(api.set);
    if (get && set) {
      set(n);
      return get();
    }
  }
  return -1;
}
