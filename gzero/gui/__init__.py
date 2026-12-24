"""PySide6 GUI of GZero."""

import os

# OpenBLAS (numpy, scipy) with one thread. k-means changes its number of threads while it runs; if another
# analysis is in a matrix routine at that moment, both wait forever and the program freezes. Must be set
# before numpy is loaded. The matrices here are small, more threads don't make them faster.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
