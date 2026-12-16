<p align="center">
  <img src="docs/assets/msspec_fast_phagen_banner.svg" alt="MSSPEC FAST PHAGEN" width="100%"/>
</p>

<p align="center">
[![Documentation](https://img.shields.io/badge/Docs-MkDocs_Material-indigo?logo=materialformkdocs)](https://medmo13.github.io/msspec_fast_phagen/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25308821.svg)](https://doi.org/10.5281/zenodo.25308821)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![CUDA + OpenMP](https://img.shields.io/badge/Backend-OpenMP%20%2B%20CUDA-76B900?logo=nvidia)](docs/methods.md)
[![Multi-Precision](https://img.shields.io/badge/Precision-Double%20%7C%20Mixed%20%7C%20Single-teal)](docs/usage.md)
</p>

<p align="center"><strong>[Documentation Site](https://medmo13.github.io/msspec_fast_phagen/) · [GitHub Wiki](https://github.com/medmo13/msspec_fast_phagen/wiki) · [Installation](#installation) · [Quickstart](#quickstart) · [Verification](#verification) · [Citation](#citation)</strong></p>

---

## Overview

`msspec_fast_phagen` provides a standalone accelerated **PHAGEN** muffin-tin potential, radial dipole/quadrupole matrix element (`fort.55`), and complex phase-shift / $T$-matrix (`fort.35`) engine integrated with `MsSpec` across Photoelectron Diffraction (`PED`), X-ray Absorption (`XAS`), and `LEED` (`EIG`).

By deduplicating equivalent atomic coordination environments into structural prototypes, parallelising three-zone cell-list Mattheiss integration and exchange-correlation evaluation across OpenMP/AVX2 and CUDA streams, and offering verified `'double'`, `'mixed'`, and `'single'` precision pipelines with lock-free `'hybrid'` CPU+GPU co-execution, `msspec_fast_phagen` scales cleanly to `10,000+`-atom ordered and disordered clusters. For the companion factorised `EDGEDP` solver, see [`medmo13/msspec_fast_SE_gpu`](https://github.com/medmo13/msspec_fast_SE_gpu).

## Key Capabilities

| Module | Features |
|---|---|
| **Stage A (`MOLPOT`)** | 3D cell-list three-zone Mattheiss construction, local-environment prototype deduplication, and `8`-digit `NAT`/`proto_index` formats (`10,000+` atoms) |
| **Stage B (`VXC`, `VREL`, Continuum, `RADIALX`)** | Hedin--Lundqvist, Dirac--Hara, and $X_\alpha$ potentials; non-relativistic, scalar-relativistic, and spin--orbit vectorized Numerov integration |
| **Precision Hierarchy (`phagen_precision`)** | IEEE `'double'`, default `'mixed'` (`tl_l2 < 1e-5`, $R_P \sim 10^{-11}$), and rescaled end-to-end FP32 `'single'` |
| **Dispatch (`phagen_backend`)** | Smart `'auto'` selector, OpenMP `'cpu'`, persistent-arena CUDA `'gpu'`, and lock-free two-ended work-stealing `'hybrid'` CPU+GPU co-execution |
| **Manifest Cache & Telemetry** | Precision-aware SHA-256 manifest cache (`phagen_cache.py`) and `calc.resources` runtime diagnostics |

## Installation

```bash
# CPU-only OpenMP build + parity test
./install.sh --test

# CUDA + OpenMP build + parity test
./install.sh --cuda --test

# Optional pip installation into active Python environment
PYTHON=/path/to/python ./install.sh --cuda --pip --test
```

Without `--pip`, set `PYTHONPATH`:

```bash
export PYTHONPATH="$(pwd)/code/src:${PYTHONPATH:-}"
```

## Quickstart

```python
from msspec.calculator import MSSPEC

calc = MSSPEC(
    spectroscopy="PED",
    algorithm="expansion",
    phagen_backend="auto",       # 'auto', 'cpu', 'gpu', or 'hybrid'
    phagen_precision="mixed",    # 'double', 'mixed', or 'single'
    nthreads=8,
    folder="./calc_cu",
)

# Run calc.get_tmatrix() or calc.get_theta_scan(...), then inspect telemetry:
# print(calc.resources["phagen_backend"], calc.resources["phagen_gpu_vram_mb"], calc.resources["phagen_host_rss_mb"])
```

## Verification

```bash
python -m unittest discover -s code/tests -v
python tests/test_phagen_standalone.py
python tests/validate_phagen_materials_and_plots.py
```

## Documentation

- **[Documentation Site](https://medmo13.github.io/msspec_fast_phagen/)** — Pipeline stages, precision/hybrid scheduling, and scaling results
- **[GitHub Wiki](https://github.com/medmo13/msspec_fast_phagen/wiki)** — Quick-reference topic index
- **[Contributing Guide](CONTRIBUTING.md)** — Contribution workflow and validation policy

## Citation

```bibtex
@software{benaissa_msspec_fast_phagen,
  author  = {Benaissa, Mohammed},
  title   = {{MsSpec Fast PHAGEN}: OpenMP & CUDA Accelerated Muffin-Tin Potential and Scattering T-Matrix Solver},
  doi     = {10.5281/zenodo.25308821},
  url     = {https://github.com/medmo13/msspec_fast_phagen},
  license = {GPL-3.0-or-later}
}
```

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`). See [LICENSE](LICENSE).
