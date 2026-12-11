# MsSpec Fast PHAGEN — OpenMP & CUDA Accelerated Potential and Scattering T-Matrix Solver

Standalone release of the accelerated **PHAGEN** muffin-tin potential, radial matrix element (`fort.55`), and complex phase-shift / T-matrix (`fort.35`) engine integrated with upstream MsSpec (photoelectron diffraction `PED`, X-ray absorption `XAS`, and LEED `EIG` spectroscopy).

This repository focuses purely on **PHAGEN acceleration and precision/backend scheduling** (with 8-digit cluster format widening in the upstream Fortran drivers up to `10,000+` atoms). For the factorised GPU/CPU Rehr–Albers `EDGEDP` Photoelectron Diffraction solver, see [`medmo13/msspec_fast_SE_gpu`](https://github.com/medmo13/msspec_fast_SE_gpu).

## Key Features

- **Exact OpenMP C++ (`CPU`) & CUDA (`GPU`) PHAGEN Pipeline** (`code/src/msspec/phagen/fortran/phagen_fast.cpp`, `gpu/phagen_gpu.cu`):
  - Structural environment deduplication (mapped transparently back to cluster prototypes), parallelized muffin-tin / Hedin–Lundqvist / Dirac–Hara / Xα exchange-correlation evaluation, vectorized log-linear Numerov continuum integration (non-relativistic, scalar-relativistic, and spin–orbit resolved), and radial dipole/quadrupole integrals.
  - Persistent GPU scratch & device arena reuse (`phagen_gpu_session_begin` / `end`) and cached absorber core wavefunctions (`corewf`).
- **Precision Control (`phagen_precision`)**:
  - `'double'`: full IEEE FP64 throughout.
  - `'mixed'` (default): fast FP32 screening/intermediates in non-critical passes while keeping FP64 continuum radial Numerov integration and spherical Bessel/Hankel matching — matches `'double'` to `< 1e-5` relative error (`tl_l2 < 1e-5`, Pendry $R_P \sim 10^{-11}$) while cutting memory & runtime on high-FP64-ratio consumer/laptop GPUs (`1:32` / `1:64` FP64:FP32).
  - `'single'`: end-to-end FP32 continuum/potential evaluation for maximum throughput on consumer GPUs (typical Pendry $R_P \in [10^{-11}, 10^{-8}]$).
- **Dynamic CPU+GPU `'hybrid'` Co-Execution**:
  - Splits potential environments and `(energy × center)` continuum tasks simultaneously across OpenMP CPU threads and CUDA GPU streams using two-ended lock-free work stealing — deterministic across runs and thread counts (`tl_diff = 0.00e+00`, `rad_diff = 0.00e+00`).
- **Smart `'auto'` Dispatch (`backend='auto'` / `phagen_backend='auto'`, default)**:
  - Evaluates requested `phagen_precision`, GPU FP64 architecture (`1:2` vs `1:32`/`1:64`), `OMP_NUM_THREADS`, prototype count `n_envs`, and `kxe * n_envs`:
    - `'single'` -> `'gpu'` when CUDA is available.
    - `'mixed'` / `'double'` -> `'cpu'` on small single-energy clusters (`n_envs <= 80` and `kxe * n_envs <= 250`), `'hybrid'` on large multi-prototype/multi-energy workloads with `1:32`/`1:64` GPUs and multi-threaded OpenMP, or `'gpu'` on `1:2` FP64 GPUs.
    - Gracefully falls back to `'cpu'` when built with `CUDA=0` or run with `CUDA_VISIBLE_DEVICES=-1`; explicit `'gpu'` or `'hybrid'` fails closed with `GPUBackendError`.
- **Verified Manifest Caching & Telemetry**:
  - SHA-256 input/output manifest (`code/src/msspec/phagen_cache.py`) with automatic invalidation on input or `phagen_precision` changes (`MSSPEC_REUSE_PHAGEN=0|1`).
  - `calc.resources` reports `phagen_backend`, `phagen_precision`, `phagen_time`, `phagen_molpot_{gpu,cpu}_envs`, `phagen_continuum_{gpu,cpu}_tasks`, `phagen_host_rss_mb`, and `phagen_gpu_vram_mb`.

## Building & Installation

```bash
# CPU-only OpenMP build + parity test against Legacy Fortran PHAGEN
./install.sh --test

# CUDA + OpenMP build + parity test (leaves CUDA=1 active)
./install.sh --cuda --test

# Optional: install into the active Python environment
PYTHON=/path/to/python ./install.sh --cuda --pip --test
```

Without `--pip`, add `code/src` to `PYTHONPATH`:

```bash
export PYTHONPATH="$(pwd)/code/src:${PYTHONPATH:-}"
```

## Quick Usage

```python
from msspec.calculator import MSSPEC

# Smart 'auto' + 'mixed' precision (default)
calc = MSSPEC(
    spectroscopy='PED',
    algorithm='expansion',
    phagen_backend='auto',       # 'auto', 'cpu', 'gpu', or 'hybrid'
    phagen_precision='mixed',    # 'double', 'mixed', or 'single'
    nthreads=8,
    folder='./calc_cu',
)

# Check telemetry after calc.get_tmatrix() or calc.get_theta_scan(...)
print(calc.resources['phagen_backend'], calc.resources['phagen_gpu_vram_mb'], calc.resources['phagen_host_rss_mb'])
```

Environment overrides (optional): `MSSPEC_PHAGEN_FAST=0` (legacy Fortran reference), `MSSPEC_PHAGEN_GPU=0|1|2`, `MSSPEC_PHAGEN_HYBRID=1`, `MSSPEC_PHAGEN_PRECISION=double|mixed|single`, `MSSPEC_PHAGEN_GPU_MAXGB=<GB>`, `MSSPEC_REUSE_PHAGEN=0|1`.

## Validation & Benchmarks (`benchmarks/`, `tests/`)

Run the standalone verification suite or the full multi-material validation + figure generator:

```bash
python -m unittest discover -s code/tests -v
python tests/test_phagen_standalone.py
python tests/validate_phagen_materials_and_plots.py
```

### Multi-Material, Core-Shell ($s, p, d, f$), Relativistic & 2D Stereographic Summary

Measured on Intel Core i7-13700H (`nthreads=8`) + NVIDIA RTX A500 Laptop GPU (4 GB `sm_86`, 1:64 FP64):

- **Core shells & physics modes vs Legacy Fortran (`benchmarks/phagen_validation_summary.md`)**:
  - Verified across `MgO` (`Mg 1s`, `O 1s`), `Si` (`2p`), `Cu` (`2p` at `55 eV`, `297 eV`, `1200 eV` `true_ke` $\ell_{\max}\approx 28$, and 3D thermal disorder $\sigma=0.05\,\text{\AA}$), `Ag` (`3d`), `W` (`4f` non-relativistic, scalar-relativistic, and spin–orbit resolved), `TiO2` (`Ti 2p`), `theta_scan`, `phi_scan`, `energy_scan`, `XAS` (`calctype='xas'`), and `LEED` (`spectroscopy='EIG'`).
  - `mixed/auto` achieves Pendry $R_P \in [1.70\times 10^{-11}, 2.16\times 10^{-10}]$ on 1D scans (`1.60e-11`–`3.08e-11` across all six 647-direction stereographic hemispheres) and `tl_l2 < 1e-5`; FP32 `single/gpu` achieves $R_P \in [3.35\times 10^{-11}, 5.52\times 10^{-09}]$ (`<= 1.67e-10` in 2D stereographic maps).
- **Speed & Memory Scaling (`50` to `10,111` atoms, warm PHAGEN wall time)**:

| Cluster | Legacy (s / RSS) | `double/cpu` (s / RSS) | `mixed/auto` (`-> bk`, s / RSS / VRAM) | `single/auto` (`-> bk`, s / RSS / VRAM) |
|---|---|---|---|---|
| `Cu N=50` | `0.585s` / `169.9 MB` | `0.045s` / `280.1 MB` | `cpu`, `0.061s` / `280.7 MB` / `0.0 MB` | `gpu`, `0.015s` / `288.0 MB` / `0.4 MB` |
| `Cu N=845` | `21.746s` / `402.2 MB` | `0.090s` / `287.3 MB` | `hybrid`, `0.038s` / `290.5 MB` / `1.6 MB` | `gpu`, `0.020s` / `290.6 MB` / `4.4 MB` |
| `Cu50 NE=51` | `10.835s` / `177.6 MB` | `0.302s` / `295.6 MB` | `hybrid`, `0.127s` / `291.7 MB` / `4.5 MB` | `gpu`, `0.027s` / `290.2 MB` / `12.1 MB` |
| `Cu N=1,142` | — | `0.110s` / `290.2 MB` | `hybrid`, `0.047s` / `293.2 MB` / `2.0 MB` | `gpu`, `0.025s` / `292.7 MB` / `5.4 MB` |
| `Cu N=5,377` | — | `0.489s` / `342.8 MB` | `hybrid`, `0.211s` / `332.0 MB` / `8.5 MB` | `gpu`, `0.134s` / `328.0 MB` / `23.4 MB` |
| `Cu N=10,111 ord` | — | `1.024s` / `400.2 MB` | `hybrid`, `0.806s` / `401.0 MB` / `10.8 MB` | `gpu`, `0.575s` / `395.8 MB` / `41.3 MB` |
| `Cu N=10,111 dis3D` | — | `16.856s` / `1617.9 MB` | `hybrid`, `5.820s` / `1434.3 MB` / `8.9 MB` | `gpu`, `2.641s` / `1389.6 MB` / `454.7 MB` |

Publication figures (`PNG` + `PDF`) are stored in [`benchmarks/figures/`](benchmarks/figures/).

## License

GPL-3.0-or-later (`LICENSE`, inherited from MsSpec / `code/license.txt`).
