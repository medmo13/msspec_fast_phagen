"""Shared PHAGEN output parsers and physical-atom comparison helpers."""
import pathlib
import re
import numpy as np
from scipy.spatial import cKDTree

def rel_err(a, b):
    """Return (max_rel_err_vs_peak, l2_rel_err)."""
    a_arr = np.asarray(a)
    b_arr = np.asarray(b)
    if a_arr.shape != b_arr.shape:
        raise AssertionError(f"Shape mismatch: {a_arr.shape} vs {b_arr.shape}")
    if a_arr.size == 0:
        return 0.0, 0.0
    if not (np.all(np.isfinite(a_arr)) and np.all(np.isfinite(b_arr))):
        raise AssertionError("Non-finite values encountered in comparison")
    peak = float(np.max(np.abs(b_arr))) + 1e-30
    diff = np.abs(a_arr - b_arr)
    mx = float(np.max(diff)) / peak
    l2 = float(np.linalg.norm(diff) / (np.linalg.norm(b_arr) + 1e-30))
    return mx, l2


def parse_fort35_tl(path):
    """Parse fort.35 / tmatrix.tl handling both 4-col (nr/sr) and 6-col (so) formats."""
    with open(path, "r") as fd:
        lines = [ln.rstrip("\n") for ln in fd]
    idx = 0
    header = [int(x) for x in lines[idx].split()]
    idx += 1
    nat, ne, itl, ipot, lmax_mode = header[:5]
    energies_ev = []
    tl_all = [[None for _ in range(ne)] for _ in range(nat)]
    lmax_all = np.zeros((nat, ne), dtype=int)
    for ie in range(ne):
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
        if idx < len(lines) and "KINETIC ENERGY POINT" in lines[idx]:
            m = re.search(r":\s*([+-]?[0-9.eEdD+-]+)\s*eV", lines[idx])
            energies_ev.append(float(m.group(1)) if m else float("nan"))
            idx += 1
        lmaxs = []
        while len(lmaxs) < nat and idx < len(lines):
            toks = lines[idx].split()
            if toks and all(re.match(r"^[+-]?\d+$", t) for t in toks):
                lmaxs.extend(int(t) for t in toks)
                idx += 1
            else:
                break
        lmaxs = lmaxs[:nat]
        lmax_all[:, ie] = lmaxs
        for ia in range(nat):
            while idx < len(lines) and "ATOM" not in lines[idx]:
                idx += 1
            if idx >= len(lines):
                raise RuntimeError(f"Unexpected EOF in {path} at ie={ie}, ia={ia}")
            idx += 1  # skip ATOM header line
            nl = lmaxs[ia] + 1
            rows = []
            float_re = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+)(?:[EeDd][+-]?\d+)?")
            for _ in range(nl):
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in float_re.findall(lines[idx])]
                rows.append(vals)
                idx += 1
            tl_all[ia][ie] = np.asarray(rows, dtype=np.float64)
    return {
        "nat": nat,
        "ne": ne,
        "itl": itl,
        "ipot": ipot,
        "lmax_mode": lmax_mode,
        "energies_ev": np.asarray(energies_ev, dtype=np.float64),
        "lmax": lmax_all,
        "tl": tl_all,
    }


def parse_fort55_rad(path):
    """Extract all scientific floating-point RME values from fort.55 / tmatrix.rad."""
    num_re = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+)[EeDd][+-]?\d+")
    vals = []
    with open(path, "r") as fd:
        for ln in fd:
            if "irregular" in ln.lower() and "==" in ln:
                continue
            for tok in num_re.findall(ln):
                vals.append(float(tok.replace("D", "E").replace("d", "e")))
    return np.asarray(vals, dtype=np.float64)


def parse_cluster_clu(path):
    """Parse cluster.clu / clus.out into (positions_rel_angs, proto_indices_1based)."""
    with open(path, "r") as fd:
        lines = [ln.rstrip("\r\n") for ln in fd if ln.strip()]
    # Line 0 is ipha (1=au, 2=angs), followed by N atom rows (fixed Fortran 3F10.4,I5 at cols 20:55)
    atom_lines = lines[1:]
    nat = len(atom_lines)
    pos = np.zeros((nat, 3), dtype=np.float64)
    proto = np.zeros(nat, dtype=int)
    for i, ln in enumerate(atom_lines):
        if (
            len(ln) >= 51
            and "." in ln[20:30]
            and "." in ln[30:40]
            and "." in ln[40:50]
        ):
            pos[i, 0] = float(ln[20:30])
            pos[i, 1] = float(ln[30:40])
            pos[i, 2] = float(ln[40:50])
            proto[i] = int(ln[50:].strip().split()[0])
        else:
            toks = ln.split()
            pos[i, 0] = float(toks[3])
            pos[i, 1] = float(toks[4])
            pos[i, 2] = float(toks[5])
            proto[i] = int(toks[6])
    return pos, proto


def compare_phagen_outputs(dir_test, dir_ref, check_rad=True, mask_legacy_so=False):
    """Compare tmatrix.tl (mapped by physical atom position), tmatrix.rad, and cluster.clu."""
    clu_t_pos, clu_t_proto = parse_cluster_clu(pathlib.Path(dir_test) / "output" / "cluster.clu")
    clu_r_pos, clu_r_proto = parse_cluster_clu(pathlib.Path(dir_ref) / "output" / "cluster.clu")
    assert clu_t_pos.shape == clu_r_pos.shape, (
        f"Cluster atom count mismatch: {clu_t_pos.shape} vs {clu_r_pos.shape}"
    )

    tree_t = cKDTree(clu_t_pos)
    dists, idx_t = tree_t.query(clu_r_pos)
    max_pos_diff = float(np.max(dists))
    assert max_pos_diff < 1e-3, f"cluster.clu position mismatch {max_pos_diff:.3e} A"

    tl_t = parse_fort35_tl(pathlib.Path(dir_test) / "output" / "tmatrix.tl")
    tl_r = parse_fort35_tl(pathlib.Path(dir_ref) / "output" / "tmatrix.tl")
    assert tl_t["ne"] == tl_r["ne"], f"ne mismatch: {tl_t['ne']} vs {tl_r['ne']}"
    assert tl_t["ipot"] == tl_r["ipot"], f"ipot mismatch: {tl_t['ipot']} vs {tl_r['ipot']}"
    assert tl_t["lmax_mode"] == tl_r["lmax_mode"], (
        f"lmax_mode mismatch: {tl_t['lmax_mode']} vs {tl_r['lmax_mode']}"
    )

    # Compare t_l mapped via physical atom coordinates (supports deduplicated prototypes!)
    p_t_mapped = clu_t_proto[idx_t]
    t_vals_test = []
    t_vals_ref = []
    k_vals_test = []
    k_vals_ref = []
    for iat in range(len(clu_r_pos)):
        pt = int(p_t_mapped[iat]) - 1
        pr = int(clu_r_proto[iat]) - 1
        for ie in range(tl_r["ne"]):
            assert tl_t["lmax"][pt, ie] == tl_r["lmax"][pr, ie], (
                f"lmax mismatch atom {iat} ie={ie}: {tl_t['lmax'][pt, ie]} vs {tl_r['lmax'][pr, ie]}"
            )
            arr_t = tl_t["tl"][pt][ie].copy()
            arr_r = tl_r["tl"][pr][ie].copy()
            if mask_legacy_so and arr_t.shape[1] >= 6 and arr_t.shape[0] > 0:
                # Legacy phagen_scf.f:15026 leaves l=0 second SO component (stmat2) uninitialized;
                # verify new backend sets it cleanly to 0.0 before masking out legacy garbage.
                assert np.all(arr_t[0, 4:6] == 0.0), (
                    f"Expected zero l=0 stmat2 in new SO output, got {arr_t[0, 4:6]}"
                )
                arr_t[0, 4:6] = 0.0
                arr_r[0, 4:6] = 0.0
            k_vals_test.append(arr_t[:, :2])
            k_vals_ref.append(arr_r[:, :2])
            t_vals_test.append(arr_t[:, 2:])
            t_vals_ref.append(arr_r[:, 2:])

    tl_err, tl_l2 = rel_err(np.concatenate(t_vals_test, axis=0), np.concatenate(t_vals_ref, axis=0))
    k_err, _ = rel_err(np.concatenate(k_vals_test, axis=0), np.concatenate(k_vals_ref, axis=0))

    rad_err = 0.0
    if check_rad:
        rad_t = parse_fort55_rad(pathlib.Path(dir_test) / "output" / "tmatrix.rad")
        rad_r = parse_fort55_rad(pathlib.Path(dir_ref) / "output" / "tmatrix.rad")
        if mask_legacy_so and rad_t.shape == (20,) and rad_r.shape == (18,):
            # Legacy phagen_scf.f:6439 leaves second SO R(l0-1) component as NaN for l0=1 (skipped by regex).
            assert rad_t[10] == 0.0 and rad_t[11] == 0.0, (
                f"Expected 0.0 at new SO dmxxa(1) slots [10:12], got {rad_t[10:12]}"
            )
            rad_t = np.delete(rad_t, [10, 11])
        assert rad_t.shape == rad_r.shape, (
            f"tmatrix.rad value count mismatch: {rad_t.shape} vs {rad_r.shape}"
        )
        rad_err, _ = rel_err(rad_t, rad_r)

    return {
        "tl_err": tl_err,
        "tl_l2": tl_l2,
        "k_err": k_err,
        "rad_err": rad_err,
        "nat_proto_test": tl_t["nat"],
        "nat_proto_ref": tl_r["nat"],
    }
