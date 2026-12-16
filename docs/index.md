<p align="center"><img src="assets/msspec_fast_phagen_banner.svg" alt="MsSpec Fast PHAGEN" width="100%"/></p>

# MsSpec Fast PHAGEN

`msspec_fast_phagen` provides OpenMP/AVX2 C++ (`phagen_fast.cpp`) and CUDA (`phagen_gpu.cu`) acceleration for `MsSpec`'s `PHAGEN` muffin-tin potential, continuum $T$-matrix (`fort.35`), and radial transition matrix-element (`fort.55`) pipeline.

## Core Components

- `code/src/msspec/phagen/fortran/phagen_fast.cpp`: Prototype deduplication, 3D cell-list `MOLPOT`, self-energy (`VXC`), scalar/Dirac continuum, and `RADIALX`.
- `code/src/msspec/phagen/fortran/gpu/phagen_gpu.cu`: Persistent device arenas (`phagen_gpu_session_begin`/`end`) and batched GPU kernels.
- `code/src/msspec/phagen_cache.py`: SHA-256 manifest verification across inputs and precision modes.
