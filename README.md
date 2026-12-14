# HieraType
An R Package for Hierarchical Cell Typing using Smoothed Metagene Scores

### Installation
```
remotes::install_github("Nanostring-Biostats/CosMx-Analysis-Scratch-Space", 
                        subdir = "_code/HieraType", ref = "Main")

```
#### Examples and vignettes

Please see this [post](https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/posts/immune-cell-typing-smooth/) for code examples and detailed methods descriptions.

For a demonstration of how to use HieraType with multiomic data, please see this [post](https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/posts/multiomics-hieratype/), where we also discuss performance benefits we've found from using both RNA and protein for cell typing.



### Performance

Most of HieraType's run time is dense matrix algebra, so speed depends mainly on the BLAS library R is linked to.

- **Use an optimized BLAS.** Check with `extSoftVersion()[["BLAS"]]`; it should mention OpenBLAS, MKL, FlexiBLAS or Accelerate/vecLib.
  HieraType prints a startup message if it detects the reference BLAS, which can be 10-100x slower on large datasets.
  - Ubuntu/Debian: `sudo apt-get install libopenblas-dev`, then restart R.
  - macOS: R can be switched to Apple's Accelerate (vecLib) BLAS; see the R for macOS FAQ.
- **Threads.** These BLAS libraries default to one thread per core, which is slower on many-core machines.
  `run_pipeline()` caps BLAS threads at `blas_threads = 8` while it runs (restoring the previous setting afterwards),
  for OpenBLAS, MKL and FlexiBLAS. For other BLAS libraries, set the thread count before starting R
  (e.g. `VECLIB_MAXIMUM_THREADS=8` on macOS). If running several pipelines on one machine at once,
  choose `blas_threads` so that jobs x threads does not exceed the number of cores.
- For reference, on a 32-core machine with OpenBLAS, a 112,846-cell pipeline ran in about 2.5 minutes
  and a 796,400-cell pipeline in about 20 minutes (~34 GB peak memory).
