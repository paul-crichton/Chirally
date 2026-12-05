#!/bin/bash
# NOTE: venv_mkl was deleted after benchmarking to save disk; recreate with
#   python3 -m venv venv_mkl && venv_mkl/bin/pip install --no-cache-dir mkl
# Run a command with Intel MKL (from venv_mkl, PyPI 'mkl' wheel) interposed over the
# reference BLAS/LAPACK bundled in the tblite PyPI wheel. Threads follow OMP_NUM_THREADS.
D=$(cd "$(dirname "$0")/.." && pwd)
export MKL_THREADING_LAYER=GNU
export MKL_NUM_THREADS=${OMP_NUM_THREADS:-1}
export LD_LIBRARY_PATH=$D/venv_mkl/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export LD_PRELOAD=$D/venv_mkl/lib/libmkl_rt.so.3
export BLAS_LABEL=mkl
exec "$@"
