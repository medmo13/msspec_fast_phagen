#!/usr/bin/env bash
# Build and optionally pip-install + verify msspec_fast_phagen.
# Usage:
#   ./install.sh [--pip] [--test] [--cuda]
#   PYTHON=/path/to/python CUDA=1 ./install.sh [--pip] [--test]

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DO_PIP=0
DO_TEST=0
CUDA="${CUDA:-0}"

while [ "$#" -gt 0 ]; do
    case "$1" in
        --pip)
            DO_PIP=1
            ;;
        --test)
            DO_TEST=1
            ;;
        --cuda)
            CUDA=1
            ;;
        -h|--help)
            cat <<'EOF'
Usage: ./install.sh [--pip] [--test] [--cuda]

Options:
  --pip    Install code/src into the target Python environment via pip
           (--no-build-isolation --no-deps).
  --test   Build and run a fast Cu50 PHAGEN CPU/GPU/Smart-auto parity test
           against legacy Fortran PHAGEN (MSSPEC_PHAGEN_FAST=0).
  --cuda   Build CUDA=1 GPU-accelerated libphagen.so (default: CUDA=0 or $CUDA).

Environment:
  PYTHON   Python executable to build and test against (default: python3 or python).
  CUDA     Set CUDA=1 to build CUDA kernels (or pass --cuda).
EOF
            exit 0
            ;;
        *)
            echo "ERROR: unknown option '$1' (see --help)" >&2
            exit 2
            ;;
    esac
    shift
done

if [ -n "${PYTHON:-}" ]; then
    PY="$PYTHON"
elif command -v python3 >/dev/null 2>&1; then
    PY="$(command -v python3)"
elif command -v python >/dev/null 2>&1; then
    PY="$(command -v python)"
else
    echo "ERROR: could not find python3 or python; set PYTHON=/path/to/python." >&2
    exit 1
fi

if ! command -v "$PY" >/dev/null 2>&1; then
    echo "ERROR: Python executable '$PY' not found." >&2
    exit 1
fi
PY="$(command -v "$PY")"
export PATH="$(dirname "$PY"):$PATH"

for tool in gfortran g++ make; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: required build tool '$tool' not found on PATH." >&2
        exit 1
    fi
done

"$PY" - <<'PYEOF'
import shutil
import sys

if sys.version_info < (3, 5):
    sys.exit(f"ERROR: Python >= 3.5 required, found {sys.version.split()[0]}.")

missing = []
for pkg in ("numpy", "scipy", "ase"):
    try:
        __import__(pkg)
    except ImportError:
        missing.append(pkg)

if missing:
    sys.exit(
        f"ERROR: missing required Python package(s): {', '.join(missing)}. "
        "Install dependencies from code/src/pip.freeze first."
    )

try:
    import numpy.f2py  # noqa: F401
except Exception as exc:
    sys.exit(f"ERROR: numpy.f2py failed to import: {exc}")

if sys.version_info >= (3, 12):
    has_meson = shutil.which("meson") is not None
    has_ninja = shutil.which("ninja") is not None
    if not (has_meson and has_ninja):
        try:
            import mesonbuild  # noqa: F401
            has_meson = True
        except ImportError:
            pass
    if not (has_meson and has_ninja):
        print(
            "WARNING: Python >= 3.12 detected and 'meson'/'ninja' not both found on PATH.\n"
            "         numpy.f2py requires meson + ninja on Python >= 3.12 (distutils was removed).\n"
            "         If the build fails, install them with: pip install meson ninja",
            file=sys.stderr,
        )
PYEOF

echo "Building MsSpec Fortran & PHAGEN extensions with $PY (CUDA=$CUDA) ..."
make -C "$ROOT/code" pybinding NO_VENV=1 CUDA="$CUDA" PYTHON="$PY"

if [ "$DO_PIP" -eq 1 ]; then
    echo "Installing msspec into $PY via pip ..."
    "$PY" -m pip install --no-build-isolation --no-deps "$ROOT/code/src"
fi

if [ "$DO_TEST" -eq 1 ]; then
    VERIFY_DIR="$ROOT/.verify_tmp"
    rm -rf "$VERIFY_DIR"
    mkdir -p "$VERIFY_DIR/mplconfig"
    cleanup() {
        rm -rf "$VERIFY_DIR"
    }
    trap cleanup EXIT

    export TMPDIR="${TMPDIR:-$VERIFY_DIR}"
    export MPLCONFIGDIR="${MPLCONFIGDIR:-$VERIFY_DIR/mplconfig}"

    if [ "$DO_PIP" -eq 1 ]; then
        PYPATH_VAL=""
    else
        PYPATH_VAL="$ROOT/code/src"
    fi

    echo "Running PHAGEN CPU/GPU/Smart-auto smoke parity test (CUDA=$CUDA) ..."
    PYTHONPATH="$PYPATH_VAL" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 "$PY" - "$ROOT" "$VERIFY_DIR" "$CUDA" <<'PYEOF'
import os
import pathlib
import sys
import numpy as np
from ase.build import bulk
from scipy.spatial import cKDTree

root = pathlib.Path(sys.argv[1])
vdir = pathlib.Path(sys.argv[2])
cuda_flag = int(sys.argv[3])
sys.path.insert(0, str(root / "tests"))
sys.path.insert(0, str(root / "code" / "src"))

from _phagen_compare import compare_phagen_outputs, rel_err
from msspec.calculator import MSSPEC
from msspec.phagen_backend import phagen_gpu_is_built
from msspec.utils import hemispherical_cluster

assert phagen_gpu_is_built() == (cuda_flag == 1), (
    f"phagen_gpu_is_built()={phagen_gpu_is_built()} expected {(cuda_flag == 1)}"
)

at = bulk("Cu", cubic=True)
cl = hemispherical_cluster(at, planes=4, emitter_plane=2)
z0 = sorted(set(np.round(cl.positions[:, 2], 4)))[2]
cands = [i for i, a in enumerate(cl) if abs(abs(a.position[2]) - z0) < 1e-3]
cl.absorber = int(min(cands, key=lambda i: cl.positions[i, 0] ** 2 + cl.positions[i, 1] ** 2))

th = np.linspace(-70.0, 70.0, 71)
runs = [("legacy", "0", {"phagen_backend": "cpu", "nthreads": 4}),
        ("fast_cpu", "1", {"phagen_backend": "cpu", "phagen_precision": "double", "nthreads": 4}),
        ("smart_auto", "1", {"phagen_backend": "auto", "phagen_precision": "mixed", "nthreads": 4})]
if cuda_flag == 1:
    runs.append(("fast_gpu", "1", {"phagen_backend": "gpu", "phagen_precision": "mixed", "nthreads": 4}))

res_cs = {}
dirs = {}
for tag, fast_env, kw in runs:
    os.environ["MSSPEC_REUSE_PHAGEN"] = "0"
    os.environ["MSSPEC_PHAGEN_FAST"] = fast_env
    fdir = vdir / tag
    c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(fdir), txt=None, **kw)
    c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    c.tmatrix_parameters.set_parameter("lmaxt", 12)
    c.calculation_parameters.set_parameter("RA_cutoff", 2)
    c.calculation_parameters.set_parameter("scattering_order", 2)
    c.set_atoms(cl)
    out = c.get_theta_scan(theta=th, phi=0.0, level="2p", kinetic_energy=297.0)
    res_cs[tag] = np.asarray(out.get_last_dset().cross_section, dtype=float)
    dirs[tag] = fdir
    print(f"  {tag:10s} -> resources phagen_backend={c.resources.get('phagen_backend')} prec={c.resources.get('phagen_precision')} vram={c.resources.get('phagen_gpu_vram_mb', 0.0):.2f}MB")

for tag in [r[0] for r in runs if r[0] != "legacy"]:
    cmp = compare_phagen_outputs(dirs[tag], dirs["legacy"], check_rad=True)
    cs_e, _ = rel_err(res_cs[tag], res_cs["legacy"])
    print(f"  {tag:10s} vs legacy: tl_err={cmp['tl_err']:.3e} rad_err={cmp['rad_err']:.3e} cs_err={cs_e:.3e}")
    assert cmp["tl_err"] < 1e-5
    assert cmp["rad_err"] < 1e-5
    assert cs_e < 1e-5
print("PHAGEN standalone install verification PASSED (< 1e-5 relative error).")
PYEOF
fi

cat <<EOF

Build complete. Add to your environment if not using --pip:
  export PYTHONPATH="$ROOT/code/src:\${PYTHONPATH:-}"
EOF
