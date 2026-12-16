# Usage & Scheduling

## Precision Modes (`phagen_precision`)

- **`'double'`**: Full IEEE FP64 across `MOLPOT`, `VXC`, `VREL`, and continuum integration.
- **`'mixed'`** *(default)*: Uses FP32 acceleration for non-critical adaptive screening while maintaining FP64 continuum Numerov integration and spherical Bessel/Hankel matching (`tl_l2 < 1e-5`, $R_P \sim 10^{-11}$).
- **`'single'`**: End-to-end FP32 pipeline with rescaled ($2^{\pm 64}$) Summed First-Difference Numerov integration for maximum GPU throughput ($R_P \in [10^{-11}, 10^{-8}]$).

## Backend Selection (`phagen_backend`)

- `'auto'` (default): Dispatches small single-energy clusters (`n_envs <= 80` and `kxe * n_envs <= 250`) to OpenMP `'cpu'`, `'single'` precision runs to `'gpu'`, and larger multi-prototype or multi-energy workloads to `'hybrid'` (two-ended lock-free work stealing) or `'gpu'` depending on the device's FP64:FP32 ratio.
- `'cpu'`, `'gpu'`, `'hybrid'`: Explicit backend selection. Explicit `'gpu'` or `'hybrid'` fails closed with `GPUBackendError` if no CUDA device is available.

## Environment Overrides

- `MSSPEC_PHAGEN_FAST=0`: Force standard Fortran reference `PHAGEN`
- `MSSPEC_PHAGEN_GPU=0|1|2`, `MSSPEC_PHAGEN_HYBRID=1`
- `MSSPEC_PHAGEN_PRECISION=double|mixed|single`
- `MSSPEC_PHAGEN_GPU_MAXGB=<GB>`, `MSSPEC_REUSE_PHAGEN=0|1`
