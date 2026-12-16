# Verification & Scaling

## Test Commands

```bash
python -m unittest discover -s code/tests -v
python tests/test_phagen_standalone.py
python tests/validate_phagen_materials_and_plots.py
```

## Multi-Material Coverage

Validated against standard Fortran `PHAGEN` across `MgO` (`Mg 1s`, `O 1s`), `Si 2p`, `Cu 2p` (`55`, `297`, `1200 eV` + 3D thermal disorder $\sigma=0.05$ Å), `Ag 3d`, `W 4f` (`NR`/`SR`/`SO`), `TiO2` (`Ti 2p`), 1D angular/energy scans, `XAS`, `LEED`, and 647-direction stereographic hemispheres (`50` to `10,111` atoms; `benchmarks/figures/`).
