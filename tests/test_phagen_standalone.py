"""Standalone validation suite for msspec_fast_phagen (CPU, GPU, hybrid, precision, Smart auto, cache, 10K+)."""

import json
import os
import pathlib
import subprocess
import sys
import tempfile
import numpy as np
from ase.build import bulk
from scipy.spatial import cKDTree

THIS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
CODE_SRC = REPO_ROOT / "code" / "src"

sys.path.insert(0, str(THIS_DIR))
sys.path.insert(0, str(CODE_SRC))

from _phagen_compare import compare_phagen_outputs, rel_err  # noqa: E402
from msspec.phagen_backend import GPUBackendError, phagen_gpu_is_built  # noqa: E402


WORKER_CODE = r"""
import json
import os
import sys
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.phagen_backend import GPUBackendError
from msspec.utils import hemispherical_cluster

cfg = json.loads(sys.argv[1])
if cfg["cluster"] == "MgO":
    at = bulk("MgO", crystalstructure="rocksalt", a=4.212, cubic=True)
elif cfg["cluster"] == "W":
    at = bulk("W", crystalstructure="bcc", a=3.165, cubic=True)
else:
    at = bulk(cfg["cluster"], cubic=True)
cl = hemispherical_cluster(at, planes=cfg["planes"], emitter_plane=cfg["ep"])
pos = cl.get_positions()
syms = cl.get_chemical_symbols()
cands = [i for i, s in enumerate(syms) if s == cfg["absorber_sym"] and abs(pos[i, 0]) < 1e-3 and abs(pos[i, 1]) < 1e-3]
if not cands:
    cands = [i for i, s in enumerate(syms) if s == cfg["absorber_sym"]]
cl.absorber = int(min(cands, key=lambda i: np.linalg.norm(pos[i])))

try:
    calc = MSSPEC(spectroscopy=cfg.get("spectroscopy", "PED"),
                  algorithm=cfg.get("algorithm", "expansion"),
                  folder=cfg["folder"], txt=None, **cfg.get("init_kwargs", {}))
    calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    calc.tmatrix_parameters.set_parameter("lmaxt", int(cfg.get("lmaxt", 12)))
    if cfg.get("rel_mode"):
        calc.muffintin_parameters.set_parameter("relativistic_mode", cfg["rel_mode"])
    if cfg.get("spectroscopy", "PED") == "PED":
        calc.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc.calculation_parameters.set_parameter("scattering_order", int(cfg.get("scattering_order", 2)))
    calc.set_atoms(cl)
    if cfg.get("calctype"):
        calc.phagen_parameters.set_parameter("calctype", cfg["calctype"])

    act = cfg["action"]
    out_arr = {}
    if act == "theta_scan":
        th = np.linspace(-70.0, 70.0, 71)
        res = calc.get_theta_scan(theta=th, phi=0.0, level=cfg.get("level", "2p"), kinetic_energy=cfg["ke"])
        out_arr["cs"] = np.asarray(res.get_last_dset().cross_section, dtype=float)
        if cfg.get("test_cache_reuse"):
            # Replay cached run
            c2 = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=cfg["folder"], txt=None, **cfg.get("init_kwargs", {}))
            c2.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
            c2.tmatrix_parameters.set_parameter("lmaxt", int(cfg.get("lmaxt", 12)))
            c2.calculation_parameters.set_parameter("RA_cutoff", 2)
            c2.calculation_parameters.set_parameter("scattering_order", int(cfg.get("scattering_order", 2)))
            c2.set_atoms(cl)
            os.environ["MSSPEC_REUSE_PHAGEN"] = "1"
            c2.get_theta_scan(theta=th, phi=0.0, level=cfg.get("level", "2p"), kinetic_energy=cfg["ke"])
            assert c2.resources.get("phagen_cache_reused") is True, "Expected verified cache hit!"
            # Verify precision change invalidates cache and recomputes automatically (default reuse mode)
            os.environ.pop("MSSPEC_REUSE_PHAGEN", None)
            kw3 = dict(cfg.get("init_kwargs", {}))
            kw3["phagen_precision"] = "single"
            c3 = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=cfg["folder"], txt=None, **kw3)
            c3.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
            c3.tmatrix_parameters.set_parameter("lmaxt", int(cfg.get("lmaxt", 12)))
            c3.calculation_parameters.set_parameter("RA_cutoff", 2)
            c3.calculation_parameters.set_parameter("scattering_order", int(cfg.get("scattering_order", 2)))
            c3.set_atoms(cl)
            c3.get_theta_scan(theta=th, phi=0.0, level=cfg.get("level", "2p"), kinetic_energy=cfg["ke"])
            assert c3.resources.get("phagen_cache_reused") is False, "Precision mismatch must invalidate cache!"
    elif act == "tmatrix":
        calc.scan_parameters.set_parameter("kinetic_energy", cfg["ke"])
        if cfg.get("spectroscopy", "PED") == "PED":
            calc.spectroscopy_parameters.set_parameter("level", cfg.get("level", "2p"))
        calc.get_tmatrix()
    elif act == "eig":
        res = calc.get_eigen_values(kinetic_energy=cfg["ke"])
        out_arr["sr"] = np.asarray(res.get_last_dset().spectral_radius, dtype=float)
    if out_arr and cfg.get("out_npz"):
        np.savez(cfg["out_npz"], **out_arr)
    print("OUT_JSON=" + json.dumps({"nat": len(cl), "resources": calc.resources}, default=str), flush=True)
except GPUBackendError as exc:
    if cfg.get("expect_gpu_error"):
        print("OUT_JSON=" + json.dumps({"gpu_error": str(exc)}), flush=True)
        sys.exit(0)
    raise
"""


def run_worker(cfg, env_extra=None):
    env = os.environ.copy()
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PYTHONPATH"] = f"{CODE_SRC}:{env.get('PYTHONPATH', '')}".rstrip(":")
    for k in list(env):
        if k.startswith("MSSPEC_") or k == "CUDA_VISIBLE_DEVICES":
            env.pop(k)
    env["MSSPEC_REUSE_PHAGEN"] = "0"
    env["OMP_NUM_THREADS"] = str(cfg.get("init_kwargs", {}).get("nthreads", 8))
    if env_extra:
        env.update(env_extra)
    p = subprocess.run([sys.executable, "-c", WORKER_CODE, json.dumps(cfg)], capture_output=True, text=True, env=env, timeout=300)
    if p.returncode != 0:
        raise RuntimeError(f"Worker failed ({cfg['folder']}):\n{p.stdout}\n{p.stderr}")
    meta = None
    for ln in p.stdout.splitlines():
        if ln.startswith("OUT_JSON="):
            meta = json.loads(ln[len("OUT_JSON="):])
    assert meta is not None, f"Missing OUT_JSON:\n{p.stdout}"
    arrs = np.load(cfg["out_npz"]) if cfg.get("out_npz") and os.path.isfile(cfg["out_npz"]) else None
    return meta, arrs


def calc_pendry_1d(th, ref, test, vi=10.0):
    fl = 1e-12 * (float(np.max(np.abs(ref))) + 1e-30)
    rs = np.where(np.abs(ref) < fl, fl, ref)
    ts = np.where(np.abs(test) < fl, fl, test)
    lr = np.gradient(ref, th) / rs
    lt = np.gradient(test, th) / ts
    yr = lr / (1.0 + (vi * lr) ** 2)
    yt = lt / (1.0 + (vi * lt) ** 2)
    return float(np.trapezoid((yt - yr) ** 2, th) / (np.trapezoid(yt ** 2 + yr ** 2, th) + 1e-30))


def main():
    assert phagen_gpu_is_built(), "Expected CUDA=1 build for standalone PHAGEN suite"
    th = np.linspace(-70.0, 70.0, 71)
    with tempfile.TemporaryDirectory(prefix="phagen_standalone_") as tmp:
        tdir = pathlib.Path(tmp)

        print("=== 1. Cu50 Precision x Backend Matrix + Cache Reuse/Invalidation ===", flush=True)
        leg_dir = tdir / "cu_leg"
        _, leg_arr = run_worker(
            {"folder": str(leg_dir), "out_npz": str(tdir / "cu_leg.npz"), "cluster": "Cu", "absorber_sym": "Cu",
             "planes": 4, "ep": 2, "ke": 297.0, "action": "theta_scan", "init_kwargs": {"phagen_backend": "cpu", "nthreads": 8}},
            {"MSSPEC_PHAGEN_FAST": "0"},
        )
        for prec in ("double", "mixed", "single"):
            for bk in ("cpu", "gpu", "hybrid", "auto"):
                tag = f"{prec}_{bk}"
                rdir = tdir / f"cu_{tag}"
                meta, arr = run_worker(
                    {"folder": str(rdir), "out_npz": str(tdir / f"cu_{tag}.npz"), "cluster": "Cu", "absorber_sym": "Cu",
                     "planes": 4, "ep": 2, "ke": 297.0, "action": "theta_scan",
                     "test_cache_reuse": (prec == "mixed" and bk == "cpu"),
                     "init_kwargs": {"phagen_precision": prec, "phagen_backend": bk, "nthreads": 8}},
                )
                cmp = compare_phagen_outputs(rdir, leg_dir, check_rad=True)
                cs_e, _ = rel_err(arr["cs"], leg_arr["cs"])
                rp = calc_pendry_1d(th, leg_arr["cs"], arr["cs"])
                res = meta["resources"]
                print(f"  {tag:13s} (-> {res['phagen_backend']:6s}) | tl={cmp['tl_err']:.2e} rad={cmp['rad_err']:.2e} cs={cs_e:.2e} R_P={rp:.2e}", flush=True)
                tol = 1e-5 if prec in ("double", "mixed") else 5e-5
                assert cmp["tl_err"] < tol and cmp["rad_err"] < tol and cs_e < 2e-5 and rp < 1e-8

        print("\n=== 2. Smart 'auto' Routing + CUDA_VISIBLE_DEVICES=-1 Guard ===", flush=True)
        m_sgl, _ = run_worker({"folder": str(tdir / "auto_sgl"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2,
                               "ke": 297.0, "action": "tmatrix", "init_kwargs": {"phagen_precision": "single", "phagen_backend": "auto", "nthreads": 8}})
        assert m_sgl["resources"]["phagen_backend"] == "gpu"

        m_small, _ = run_worker({"folder": str(tdir / "auto_sm"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2,
                                 "ke": 297.0, "action": "tmatrix", "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "auto", "nthreads": 8}})
        assert m_small["resources"]["phagen_backend"] == "cpu"

        m_1142, _ = run_worker({"folder": str(tdir / "auto_1142"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 11, "ep": 10,
                                "ke": 297.0, "action": "tmatrix", "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "auto", "nthreads": 8}})
        assert m_1142["resources"]["phagen_backend"] == "hybrid"

        m_nocuda_auto, _ = run_worker({"folder": str(tdir / "nocuda_auto"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2,
                                       "ke": 297.0, "action": "tmatrix", "init_kwargs": {"phagen_backend": "auto", "nthreads": 8}},
                                      {"CUDA_VISIBLE_DEVICES": "-1"})
        assert m_nocuda_auto["resources"]["phagen_backend"] == "cpu"

        for bad_bk in ("gpu", "hybrid"):
            m_err, _ = run_worker({"folder": str(tdir / f"nocuda_{bad_bk}"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2,
                                   "ke": 297.0, "action": "tmatrix", "expect_gpu_error": True,
                                   "init_kwargs": {"phagen_backend": bad_bk, "nthreads": 8}},
                                  {"CUDA_VISIBLE_DEVICES": "-1"})
            assert "gpu_error" in m_err
        print("  Smart 'auto' + CUDA_VISIBLE_DEVICES=-1 guard PASSED.", flush=True)

        print("\n=== 3. Multi-Material & Mode Parity (MgO 1s, W 4f SO, Cu XAS, Cu LEED EIG) ===", flush=True)
        for cid, sp in [
            ("mgo_1s", {"cluster": "MgO", "absorber_sym": "Mg", "planes": 4, "ep": 2, "level": "1s", "ke": 200.0, "action": "theta_scan", "check_rad": True}),
            ("w_4f_so", {"cluster": "W", "absorber_sym": "W", "planes": 5, "ep": 2, "level": "4f", "ke": 300.0, "rel_mode": "spin_orbit_resolved", "action": "tmatrix", "mask_so": True, "check_rad": True}),
            ("cu_xas", {"cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2, "level": "2p", "calctype": "xas", "ke": [68.0, 297.0, 4], "action": "tmatrix", "check_rad": True}),
            ("cu_leed", {"cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "ep": 2, "spectroscopy": "EIG", "algorithm": "inversion", "calctype": "led", "lmaxt": 5, "ke": [50.0, 150.0, 3], "action": "eig", "check_rad": False}),
        ]:
            d_leg = tdir / f"{cid}_leg"
            d_fst = tdir / f"{cid}_fst"
            ml, al = run_worker(dict(sp, folder=str(d_leg), out_npz=str(tdir / f"{cid}_leg.npz"), init_kwargs={"phagen_backend": "cpu", "nthreads": 8}), {"MSSPEC_PHAGEN_FAST": "0"})
            mf, af = run_worker(dict(sp, folder=str(d_fst), out_npz=str(tdir / f"{cid}_fst.npz"), init_kwargs={"phagen_precision": "mixed", "phagen_backend": "gpu", "nthreads": 8}))
            cmp = compare_phagen_outputs(d_fst, d_leg, check_rad=sp["check_rad"], mask_legacy_so=bool(sp.get("mask_so", False)))
            if cid == "mgo_1s":
                # Default Chebyshev V_xc converges HL quadrature to eps=1e-8 (fixing legacy Fortran eps=1e-3's
                # 2.36% error around rs=0.364 at 200 eV); verify both strict CHEB=0 legacy parity and CHEB=1 R_P + CPU/GPU parity.
                d_c0 = tdir / f"{cid}_c0"
                d_c1_cpu = tdir / f"{cid}_c1cpu"
                run_worker(dict(sp, folder=str(d_c0), out_npz=str(tdir / f"{cid}_c0.npz"), init_kwargs={"phagen_precision": "mixed", "phagen_backend": "gpu", "nthreads": 8}), {"MSSPEC_PHAGEN_VXC_CHEB": "0"})
                run_worker(dict(sp, folder=str(d_c1_cpu), out_npz=str(tdir / f"{cid}_c1cpu.npz"), init_kwargs={"phagen_precision": "double", "phagen_backend": "cpu", "nthreads": 8}))
                cmp_c0 = compare_phagen_outputs(d_c0, d_leg, check_rad=True)
                cmp_cg = compare_phagen_outputs(d_fst, d_c1_cpu, check_rad=True)
                rp_mgo = calc_pendry_1d(th, al["cs"], af["cs"])
                assert cmp_c0["tl_err"] < 1e-5 and cmp_c0["rad_err"] < 1e-5, f"mgo_1s CHEB=0 cmp={cmp_c0}"
                assert cmp_cg["tl_err"] < 1e-6 and cmp["rad_err"] < 1e-5 and cmp["tl_err"] < 2e-4 and rp_mgo < 1e-6
                print(f"  {cid:10s} | tl(exact)={cmp['tl_err']:.2e} tl(CHEB=0)={cmp_c0['tl_err']:.2e} cpu/gpu={cmp_cg['tl_err']:.2e} R_P={rp_mgo:.2e} PASSED", flush=True)
                continue
            assert cmp["tl_err"] < 1e-5 and cmp["rad_err"] < 1e-5, f"{cid} cmp={cmp}"
            if al is not None:
                key = "cs" if "cs" in al.files else "sr"
                ce, _ = rel_err(af[key], al[key])
                assert ce < 1e-5
            print(f"  {cid:10s} | tl={cmp['tl_err']:.2e} rad={cmp['rad_err']:.2e} PASSED", flush=True)

        print("\n=== 4. Hybrid Determinism & 10,111-Atom Scale Telemetry ===", flush=True)
        d_h8a = tdir / "hyb_8a"
        d_h8b = tdir / "hyb_8b"
        d_h2 = tdir / "hyb_2"
        run_worker({"folder": str(d_h8a), "cluster": "Cu", "absorber_sym": "Cu", "planes": 6, "ep": 4, "ke": 297.0, "action": "tmatrix",
                    "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "hybrid", "nthreads": 8}})
        run_worker({"folder": str(d_h8b), "cluster": "Cu", "absorber_sym": "Cu", "planes": 6, "ep": 4, "ke": 297.0, "action": "tmatrix",
                    "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "hybrid", "nthreads": 8}})
        run_worker({"folder": str(d_h2), "cluster": "Cu", "absorber_sym": "Cu", "planes": 6, "ep": 4, "ke": 297.0, "action": "tmatrix",
                    "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "hybrid", "nthreads": 2}})
        assert compare_phagen_outputs(d_h8b, d_h8a, check_rad=True)["tl_err"] < 1e-12
        assert compare_phagen_outputs(d_h2, d_h8a, check_rad=True)["tl_err"] < 1e-12

        m10k, _ = run_worker({"folder": str(tdir / "cu_10111"), "cluster": "Cu", "absorber_sym": "Cu", "planes": 22, "ep": 21,
                              "ke": 297.0, "action": "tmatrix",
                              "init_kwargs": {"phagen_precision": "mixed", "phagen_backend": "auto", "nthreads": 8}})
        r10k = m10k["resources"]
        print(f"  Cu N={m10k['nat']} -> backend={r10k['phagen_backend']} t={r10k['phagen_time']:.3f}s RSS={r10k['phagen_host_rss_mb']}MB VRAM={r10k['phagen_gpu_vram_mb']}MB", flush=True)
        assert m10k["nat"] == 10111 and r10k["phagen_backend"] in ("hybrid", "gpu")
        assert r10k["phagen_host_rss_mb"] > 0 and r10k["phagen_gpu_vram_mb"] > 0

    print("\nALL STANDALONE PHAGEN TESTS PASSED!", flush=True)


if __name__ == "__main__":
    main()
