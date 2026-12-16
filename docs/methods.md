# Physical & Numerical Formulation

## Stage A: Prototype Deduplication & Cell-List Mattheiss Superposition

Clusters with up to `10,000+` atoms are grouped into equivalence classes of identical radial coordination shells ($\le 10^{-5}$ Å tolerance). Only unique local environments enter three-zone 3D cell-list Mattheiss integration (`MOLPOT`), avoiding $O(N^2)$ redundant scans and propagating the converged radial potentials back to all sites.

## Stage B: Optical Self-Energy & Relativistic Continuum

Supports Hedin--Lundqvist, Dirac--Hara, and $X_\alpha$ exchange-correlation potentials alongside non-relativistic, scalar-relativistic, and spin--orbit resolved log-linear Numerov integration. Both Stage A environments and Stage B `(energy, prototype)` channels feed two-ended lock-free queues shared concurrently between OpenMP threads and CUDA streams (`tl_diff = 0.00e+00`, `rad_diff = 0.00e+00` across `nthreads=2, 4, 8`).
