#!/usr/bin/env python3
"""
Clean-room, zero-trust, 100% exact arithmetic (int / Fraction only, ZERO floats)
verifier for the 2D spin-1/2 Shastry-Sutherland dimer-phase witness (g = 30/47):
  - Check 1: Exact Shastry-Sutherland lattice & Hamiltonian tiling identity
             (infinite lattice Z^2 + explicit periodic tori L = 6, 8, 10 + L=4 overlap check)
  - Check 2: Exact SU(2) spin-rotation invariance, exact singlet kernel, and
             exact Z_2^3 cluster symmetry invariance
  - Check 3 (Huber et al. 2024): Exact rational feasibility of the Eq. (17) & Eq. (24)
             relaxation point and the >= 13/376 per-site improvement at g = 30/47
  - Check 4: Negative controls (tiling perturbation rejection)
  - Check 5: Post-semantic release integrity (inventory, .git, .zenodo.json,
             ORCID ISO 7064 MOD 11-2, SHA256SUMS, pinned immutable digests, PNG structure)
"""

import sys

sys.dont_write_bytecode = True

import copy
import os
import shutil
import stat
import subprocess
import tempfile
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

from release_io import (  # noqa: E402
    IMMUTABLE_RELEASE_SHA256,
    decode_strict_utf8_text,
    dumps_strict_json,
    parse_strict_json_bytes,
    python_subproc_flags,
    read_regular_file_bytes,
    require,
    require_exact_int,
    resolve_safe_path,
    validate_git_directory,
    validate_git_ref_name,
    validate_orcid,
    validate_witness_schema,
    validate_zenodo_metadata_bytes,
    verify_release_integrity,
)


# =============================================================================
# 1. Exact spin-1/2 single-dimer algebra in singlet-triplet basis
# =============================================================================
def build_single_dimer_operators():
    def kron2(A, B):
        M = [[Fraction(0)] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for l in range(2):
                        M[2 * i + k][2 * j + l] = A[i][j] * B[k][l]
        return M

    I2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    sz = [[Fraction(1, 2), Fraction(0)], [Fraction(0), Fraction(-1, 2)]]
    sp = [[Fraction(0), Fraction(1)], [Fraction(0), Fraction(0)]]
    sm = [[Fraction(0), Fraction(0)], [Fraction(1), Fraction(0)]]

    S1z = kron2(sz, I2)
    S1p = kron2(sp, I2)
    S1m = kron2(sm, I2)
    S2z = kron2(I2, sz)
    S2p = kron2(I2, sp)
    S2m = kron2(I2, sm)

    V = [
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(1), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(-1), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
    ]
    D = [2, 1, 2, 1]

    def matmul(A, B):
        n = len(A)
        return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def trans(A):
        n = len(A)
        return [[A[j][i] for j in range(n)] for i in range(n)]

    Vt = trans(V)

    def to_st_scaled(O, scale_sqrt2=False):
        M = matmul(Vt, matmul(O, V))
        res = [[Fraction(0)] * 4 for _ in range(4)]
        for a in range(4):
            for b in range(4):
                val = M[a][b]
                if val == 0:
                    continue
                prod = D[a] * D[b]
                if not scale_sqrt2:
                    if prod not in (1, 4):
                        raise ValueError(f"Irrational entry at ({a},{b})")
                    denom = 1 if prod == 1 else 2
                    res[a][b] = val / denom
                else:
                    if prod != 2:
                        raise ValueError(f"Expected sqrt(2) entry at ({a},{b}), got prod={prod}")
                    res[a][b] = val
        return res

    ops = {
        "S1z": to_st_scaled(S1z, False),
        "S2z": to_st_scaled(S2z, False),
        "r2S1p": to_st_scaled(S1p, True),
        "r2S1m": to_st_scaled(S1m, True),
        "r2S2p": to_st_scaled(S2p, True),
        "r2S2m": to_st_scaled(S2m, True),
    }

    S1dotS2_comp = [
        [
            sum(
                S1z[i][k] * S2z[k][j]
                + Fraction(1, 2) * (S1p[i][k] * S2m[k][j] + S1m[i][k] * S2p[k][j])
                for k in range(4)
            )
            for j in range(4)
        ]
        for i in range(4)
    ]
    S1dotS2_st = to_st_scaled(S1dotS2_comp, False)
    expected_S1S2 = [
        [Fraction(-3, 4), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1, 4), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1, 4), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1, 4)],
    ]
    if S1dotS2_st != expected_S1S2:
        raise ValueError("S1.S2 singlet-triplet matrix mismatch")

    P_st = [
        [S1dotS2_st[i][j] + (Fraction(3, 4) if i == j else Fraction(0)) for j in range(4)]
        for i in range(4)
    ]
    expected_P = [
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
    ]
    require(P_st == expected_P, "Triplet projector P mismatch")
    ops["P"] = P_st

    ops["Tz"] = [[ops["S1z"][i][j] + ops["S2z"][i][j] for j in range(4)] for i in range(4)]
    ops["r2Tp"] = [[ops["r2S1p"][i][j] + ops["r2S2p"][i][j] for j in range(4)] for i in range(4)]
    ops["r2Tm"] = [[ops["r2S1m"][i][j] + ops["r2S2m"][i][j] for j in range(4)] for i in range(4)]

    for name in ("Tz", "r2Tp", "r2Tm"):
        for r in range(4):
            for c in range(4):
                if ops[name][r][c].denominator != 1:
                    raise ValueError(f"{name} entry at ({r},{c}) is not integer")

    SWAP_comp = [
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
    ]
    SWAP_st = to_st_scaled(SWAP_comp, False)
    expected_SWAP = [
        [Fraction(-1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
    ]
    require(SWAP_st == expected_SWAP, "SWAP operator matrix mismatch")

    sx = [[Fraction(0), Fraction(1)], [Fraction(1), Fraction(0)]]
    FLIP_comp = kron2(sx, sx)
    FLIP_st = to_st_scaled(FLIP_comp, False)
    expected_FLIP = [
        [Fraction(-1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
    ]
    require(FLIP_st == expected_FLIP, "FLIP operator matrix mismatch")

    return ops


def two_dimer_spin_dot(ops, which_a, which_b):
    """
    Exact 16x16 matrix (dict of (r, c) -> Fraction) for S_a(which_a) . S_b(which_b).
    """
    Az = ops[f"S{which_a}z"]
    Ap = ops[f"r2S{which_a}p"]
    Am = ops[f"r2S{which_a}m"]
    Bz = ops[f"S{which_b}z"]
    Bp = ops[f"r2S{which_b}p"]
    Bm = ops[f"r2S{which_b}m"]
    res = {}
    for ra in range(4):
        for ca in range(4):
            az, ap, am = Az[ra][ca], Ap[ra][ca], Am[ra][ca]
            if az == 0 and ap == 0 and am == 0:
                continue
            for rb in range(4):
                for cb in range(4):
                    val = az * Bz[rb][cb] + Fraction(1, 4) * (ap * Bm[rb][cb] + am * Bp[rb][cb])
                    if val != 0:
                        res[(4 * ra + rb, 4 * ca + cb)] = val
    return res


# =============================================================================
# 2. Check 2: Symmetry, Singlet Kernel, and Exact SU(2) Invariance of Witness
# =============================================================================
def check_blocks_algebra(witness, ops):
    print("=== CHECK 2a: Block Symmetry, Vacuum Kernel, and Exact SU(2) Invariance ===")
    Tz = [[int(ops["Tz"][r][c]) for c in range(4)] for r in range(4)]
    r2Tp = [[int(ops["r2Tp"][r][c]) for c in range(4)] for r in range(4)]
    r2Tm = [[int(ops["r2Tm"][r][c]) for c in range(4)] for r in range(4)]

    def build_tot_op(single_op, k):
        dim = 4 ** k
        adj = [[] for _ in range(dim)]
        for st in range(dim):
            digits = [(st >> (2 * (k - 1 - p))) & 3 for p in range(k)]
            for p in range(k):
                d = digits[p]
                for nd in range(4):
                    v = single_op[nd][d]
                    if v != 0:
                        nst = st + ((nd - d) << (2 * (k - 1 - p)))
                        adj[nst].append((st, v))
        return adj

    tot_ops = {}
    for k in (1, 2, 3):
        tot_ops[k] = {
            "Tz": build_tot_op(Tz, k),
            "r2Tp": build_tot_op(r2Tp, k),
            "r2Tm": build_tot_op(r2Tm, k),
        }

    blocks = witness["blocks"]
    total_nnz = 0
    for b_idx, (supp, entries) in enumerate(blocks):
        k = len(supp)
        if k not in (1, 2, 3):
            raise ValueError(f"Unexpected support size {k} in block {b_idx}")
        if supp != sorted(supp) or len(set(supp)) != k:
            raise ValueError(f"Unsorted or duplicate support in block {b_idx}")
        for s in supp:
            s_int = require_exact_int(s, f"block[{b_idx}].supp")
            if not (0 <= s_int <= 8):
                raise ValueError(f"Support index out of bounds in block {b_idx}")
        dim = 4 ** k
        M = {}
        for r, c, v in entries:
            r_int = require_exact_int(r, f"block[{b_idx}].row")
            c_int = require_exact_int(c, f"block[{b_idx}].col")
            v_int = require_exact_int(v, f"block[{b_idx}].val")
            if not (0 <= r_int < dim and 0 <= c_int < dim):
                raise ValueError(f"Matrix index ({r_int},{c_int}) out of range in block {b_idx}")
            if (r_int, c_int) in M:
                raise ValueError(f"Duplicate entry ({r_int},{c_int}) in block {b_idx}")
            if v_int != 0:
                M[(r_int, c_int)] = v_int
        total_nnz += len(entries)

        for (r, c), v in M.items():
            if M.get((c, r), 0) != v:
                raise ValueError(f"Block {b_idx} not symmetric at ({r},{c})")

        for (r, c), _ in M.items():
            if r == 0 or c == 0:
                raise ValueError(f"Block {b_idx} does not annihilate singlet vacuum at ({r},{c})")

        rows_M = defaultdict(list)
        cols_M = defaultdict(list)
        for (r, c), v in M.items():
            rows_M[r].append((c, v))
            cols_M[c].append((r, v))

        for op_name in ("Tz", "r2Tp", "r2Tm"):
            op_adj = tot_ops[k][op_name]
            comm = defaultdict(int)
            for i in range(dim):
                for m, ov in op_adj[i]:
                    for j, mv in rows_M.get(m, ()):
                        comm[(i, j)] += ov * mv
            for m in range(dim):
                for j, ov in op_adj[m]:
                    for i, mv in cols_M.get(m, ()):
                        comm[(i, j)] -= mv * ov
            nonzero = [(rc, val) for rc, val in comm.items() if val != 0]
            if nonzero:
                raise ValueError(f"Block {b_idx} (supp={supp}) fails [M, {op_name}]=0 at {nonzero[0][0]}")

    print(f"PASS: All {len(blocks)} blocks ({total_nnz} entries) are exact integer symmetric,")
    print("      kill the local dimer-singlet product state |D>, and satisfy EXACT")
    print("      [B, S_tot^z] = [B, sqrt(2)*S_tot^+] = [B, sqrt(2)*S_tot^-] = 0 (strict SU(2) invariance)!")


# =============================================================================
# 3. Check 1: Exact Shastry-Sutherland Lattice & Hamiltonian Tiling Identity
# =============================================================================
def dimer_spins(X, Y):
    """Return physical square-lattice coordinates (pos_spin1, pos_spin2) of dimer (X, Y)."""
    i, j = X + Y, X - Y
    if (X + Y) % 2 == 0:
        return (i + 1, j + 1), (i, j)
    return (i + 1, j), (i, j + 1)


def patch_index_to_xy(idx):
    return (idx // 3 - 1, idx % 3 - 1)


def embed_block(supp, entries, X0, Y0, sx, sy):
    k = len(supp)
    center_odd = (X0 + Y0) & 1
    phys_coords = []
    flip_flags = []
    for idx in supp:
        x, y = patch_index_to_xy(idx)
        p_odd = (x + y) & 1
        if center_odd == 0:
            X = X0 + sx * x
            Y = Y0 + sy * y
            flip = (sx == -1) if (p_odd == 0) else (sy == -1)
        else:
            X = X0 + sx * y
            Y = Y0 + sy * x
            flip = (sy == -1) if (p_odd == 0) else (sx == -1)
        phys_coords.append((X, Y))
        flip_flags.append(flip)

    order = sorted(range(k), key=lambda p: phys_coords[p])
    sorted_phys = tuple(phys_coords[p] for p in order)
    dim = 4 ** k
    new_idx = [0] * dim
    new_sgn = [1] * dim
    for st in range(dim):
        digits = [(st >> (2 * (k - 1 - p))) & 3 for p in range(k)]
        sgn = 1
        for p in range(k):
            if flip_flags[p] and digits[p] == 0:
                sgn = -sgn
        nst = 0
        for p in order:
            nst = (nst << 2) | digits[p]
        new_idx[st] = nst
        new_sgn[st] = sgn

    mapped = {}
    for r, c, v in entries:
        nr, nc = new_idx[r], new_idx[c]
        nv = v * new_sgn[r] * new_sgn[c]
        if nv != 0:
            mapped[(nr, nc)] = nv
    return sorted_phys, mapped


def check_infinite_lattice_tiling(witness, ops, verbose=True):
    u = require_exact_int(witness["unit"], "witness.unit")
    e = require_exact_int(witness["exchange"], "witness.exchange")
    blocks = witness["blocks"]

    totals = defaultdict(lambda: defaultdict(int))
    anchors = {(0, 0): 0, (1, 0): 1}
    for X0 in range(-2, 4):
        for Y0 in range(-2, 3):
            for sx in (-1, 1):
                for sy in (-1, 1):
                    for supp, entries in blocks:
                        sorted_phys, mapped = embed_block(supp, entries, X0, Y0, sx, sy)
                        d0 = sorted_phys[0]
                        if d0 in anchors:
                            key = (anchors[d0], tuple((d[0] - d0[0], d[1] - d0[1]) for d in sorted_phys))
                            acc = totals[key]
                            for rc, v in mapped.items():
                                acc[rc] += v

    nonzero_classes = {}
    for key, acc in totals.items():
        nz = {rc: v for rc, v in acc.items() if v != 0}
        if nz:
            nonzero_classes[key] = nz

    if verbose:
        print("\n=== CHECK 1a: Infinite Lattice Z^2 Exact Operator Tiling Identity ===")
        print(f"Total distinct canonical support classes encountered: {len(totals)}")
        print(f"Nonzero support classes after summation: {len(nonzero_classes)}")

    site_to_dimer = {}
    for X in range(-6, 7):
        for Y in range(-6, 7):
            s1, s2 = dimer_spins(X, Y)
            if s1 in site_to_dimer or s2 in site_to_dimer:
                raise ValueError(f"Dimer site overlap at ({s1}, {s2})")
            site_to_dimer[s1] = ((X, Y), 1)
            site_to_dimer[s2] = ((X, Y), 2)
    for a in range(-4, 5):
        for b in range(-4, 5):
            if (a, b) not in site_to_dimer:
                raise ValueError(f"Site {(a, b)} not covered by any dimer")

    expected = {}
    for d0, p0 in anchors.items():
        key1 = (p0, ((0, 0),))
        expected[key1] = {
            (r, c): 36 * u * int(ops["P"][r][c])
            for r in range(4)
            for c in range(4)
            if ops["P"][r][c] != 0
        }

    square_pairs = defaultdict(list)
    seen_edges = set()
    for a in range(-3, 5):
        for b in range(-3, 5):
            for (na, nb) in ((a + 1, b), (a, b + 1)):
                edge = tuple(sorted(((a, b), (na, nb))))
                if edge in seen_edges:
                    continue
                seen_edges.add(edge)
                da, wa = site_to_dimer[edge[0]]
                db, wb = site_to_dimer[edge[1]]
                if da == db:
                    raise ValueError(f"Square edge {edge} lies inside one dimer {da}")
                if da < db:
                    d_min, w_min, d_max, w_max = da, wa, db, wb
                else:
                    d_min, w_min, d_max, w_max = db, wb, da, wa
                if d_min in anchors:
                    square_pairs[(d_min, d_max)].append((w_min, w_max))

    for (d_min, d_max), spin_links in square_pairs.items():
        if len(spin_links) != 2:
            raise ValueError(f"Expected 2 square edges between {d_min} and {d_max}, got {len(spin_links)}")
        p0 = anchors[d_min]
        key2 = (p0, ((0, 0), (d_max[0] - d_min[0], d_max[1] - d_min[1])))
        acc = defaultdict(Fraction)
        for (w1, w2) in spin_links:
            term = two_dimer_spin_dot(ops, w1, w2)
            for rc, val in term.items():
                acc[rc] += 36 * e * val
        expected[key2] = {}
        for rc, val in acc.items():
            if val != 0:
                if val.denominator != 1:
                    raise ValueError("Non-integer expected entry in tiling identity")
                expected[key2][rc] = int(val)

    if set(nonzero_classes.keys()) != set(expected.keys()):
        missing = set(expected.keys()) - set(nonzero_classes.keys())
        extra = set(nonzero_classes.keys()) - set(expected.keys())
        return False, f"Support class mismatch! missing={missing}, extra={extra}"

    for key in sorted(expected.keys()):
        if nonzero_classes[key] != expected[key]:
            diffs = []
            for rc in set(nonzero_classes[key]) | set(expected[key]):
                a, b = nonzero_classes[key].get(rc, 0), expected[key].get(rc, 0)
                if a != b:
                    diffs.append((rc, a, b))
            return False, f"Matrix mismatch on class {key}: {diffs[:5]}"

    if verbose:
        print("PASS: Infinite Z^2 lattice identity holds EXACTLY!")
        print(f"      - Every 1-dimer support (both parities): exact 36*u * P_d (36*{u} = {36 * u})")
        print(f"      - Every nearest-neighbor dimer pair (all {len(square_pairs)} anchored bond types): exact 36*e * (S_u.S_v + S_u'.S_v')")
        print(f"      - All {len(totals) - len(expected)} higher/longer-range ghost support classes cancel to EXACT ZERO!")
        print(f"      => sum_{{centers, 4 signs}} C_embedded = 36*u * B(g = {Fraction(e, u)}) EXACTLY!")
    return True, "OK"


def check_periodic_tori(witness, ops, sizes=(6, 8, 10)):
    print(f"\n=== CHECK 1b: Explicit Periodic Torus Tiling Verification (L = {sizes}) ===")
    u = require_exact_int(witness["unit"], "witness.unit")
    e = require_exact_int(witness["exchange"], "witness.exchange")
    blocks = witness["blocks"]

    for L in (4,) + tuple(sizes):
        require(type(L) is int and L % 2 == 0 and L >= 4, "Torus size L must be even int >= 4")
        dimer_by_ij = {}
        site_to_dimer = {}
        for i in range(L):
            for j in range(L):
                if (i + j) % 2 == 0:
                    d_id = (i, j)
                    if i % 2 == 0:
                        s1 = ((i + 1) % L, (j + 1) % L)
                        s2 = (i, j)
                    else:
                        s1 = ((i + 1) % L, j)
                        s2 = (i, (j + 1) % L)
                    if s1 in site_to_dimer or s2 in site_to_dimer:
                        raise ValueError(f"Torus site overlap at L={L}")
                    site_to_dimer[s1] = (d_id, 1)
                    site_to_dimer[s2] = (d_id, 2)
                    dimer_by_ij[d_id] = (s1, s2)
        if len(dimer_by_ij) != (L * L) // 2 or len(site_to_dimer) != L * L:
            raise ValueError(f"Torus dimer count mismatch at L={L}")

        patch_imgs = set()
        for x in (-1, 0, 1):
            for y in (-1, 0, 1):
                patch_imgs.add(((x + y) % L, (x - y) % L))
        if L == 4:
            print(
                f"L = 4: 3x3 patch maps to only {len(patch_imgs)} distinct dimers "
                "(< 9, self-overlap as expected; needs separate 16-site check)."
            )
            continue
        if len(patch_imgs) != 9:
            raise ValueError(f"Unexpected self-overlap at L={L}")

        torus_totals = defaultdict(lambda: defaultdict(int))
        for (i0, j0) in dimer_by_ij:
            X0 = (i0 + j0) // 2
            Y0 = (i0 - j0) // 2
            for sx in (-1, 1):
                for sy in (-1, 1):
                    for supp, entries in blocks:
                        k = len(supp)
                        center_odd = (X0 + Y0) & 1
                        t_coords = []
                        flip_flags = []
                        for idx in supp:
                            x, y = patch_index_to_xy(idx)
                            p_odd = (x + y) & 1
                            if center_odd == 0:
                                X, Y = X0 + sx * x, Y0 + sy * y
                                flip = (sx == -1) if (p_odd == 0) else (sy == -1)
                            else:
                                X, Y = X0 + sx * y, Y0 + sy * x
                                flip = (sy == -1) if (p_odd == 0) else (sx == -1)
                            t_coords.append(((X + Y) % L, (X - Y) % L))
                            flip_flags.append(flip)
                        if len(set(t_coords)) != k:
                            raise ValueError(f"Self-overlap in block at L={L}")
                        order = sorted(range(k), key=lambda p: t_coords[p])
                        key = tuple(t_coords[p] for p in order)
                        dim = 4 ** k
                        new_idx = [0] * dim
                        new_sgn = [1] * dim
                        for st in range(dim):
                            digits = [(st >> (2 * (k - 1 - p))) & 3 for p in range(k)]
                            sgn = 1
                            for p in range(k):
                                if flip_flags[p] and digits[p] == 0:
                                    sgn = -sgn
                            nst = 0
                            for p in order:
                                nst = (nst << 2) | digits[p]
                            new_idx[st] = nst
                            new_sgn[st] = sgn
                        acc = torus_totals[key]
                        for r, c, v in entries:
                            nr, nc = new_idx[r], new_idx[c]
                            acc[(nr, nc)] += v * new_sgn[r] * new_sgn[c]

        nz_torus = {
            k: {rc: v for rc, v in acc.items() if v != 0}
            for k, acc in torus_totals.items()
        }
        nz_torus = {k: v for k, v in nz_torus.items() if v}

        exp_torus = {}
        for d_id in dimer_by_ij:
            exp_torus[(d_id,)] = {
                (r, c): 36 * u * int(ops["P"][r][c])
                for r in range(4)
                for c in range(4)
                if ops["P"][r][c] != 0
            }
        pair_links = defaultdict(list)
        edge_count = 0
        for a in range(L):
            for b in range(L):
                for (na, nb) in (((a + 1) % L, b), (a, (b + 1) % L)):
                    edge_count += 1
                    da, wa = site_to_dimer[(a, b)]
                    db, wb = site_to_dimer[(na, nb)]
                    if da == db:
                        raise ValueError(f"Square edge inside single dimer on L={L}")
                    if da < db:
                        pair_links[(da, db)].append((wa, wb))
                    else:
                        pair_links[(db, da)].append((wb, wa))
        if edge_count != 2 * L * L:
            raise ValueError(f"Unexpected square edge count on L={L}")
        for pair_key, links in pair_links.items():
            acc = defaultdict(Fraction)
            for (w1, w2) in links:
                for rc, val in two_dimer_spin_dot(ops, w1, w2).items():
                    acc[rc] += 36 * e * val
            exp_torus[pair_key] = {}
            for rc, val in acc.items():
                if val != 0:
                    if val.denominator != 1:
                        raise ValueError(f"Non-integer torus entry on L={L}")
                    exp_torus[pair_key][rc] = int(val)

        if nz_torus != exp_torus:
            raise ValueError(f"Torus L={L} tiling identity mismatch")
        print(
            f"PASS L = {L:2d} ({L * L:3d} sites, {len(dimer_by_ij):2d} dimers, {edge_count:3d} square edges): "
            "EXACT match with 36*u*B_torus(30/47), 0 ghost terms!"
        )


# =============================================================================
# 4. Check 2b: Exact Z_2^3 Cluster Symmetries [C, R_X] = [C, R_Y] = [C, Z] = 0
# =============================================================================
def check_cluster_symmetries(witness):
    print("\n=== CHECK 2b: Exact Cluster Z_2^3 Symmetry Invariance ([C, R_X] = [C, R_Y] = [C, Z] = 0) ===")
    C = {}
    for supp, entries in witness["blocks"]:
        C[tuple(supp)] = {(r, c): v for r, c, v in entries if v != 0}

    def transform_C(mode):
        out = defaultdict(lambda: defaultdict(int))
        for supp, mat in C.items():
            k = len(supp)
            new_supp = []
            for idx in supp:
                x, y = patch_index_to_xy(idx)
                if mode == "RX":
                    nx, ny = -x, y
                elif mode == "RY":
                    nx, ny = x, -y
                else:
                    nx, ny = x, y
                new_supp.append((nx + 1) * 3 + (ny + 1))
            order = sorted(range(k), key=lambda p: new_supp[p])
            key = tuple(new_supp[p] for p in order)

            dim = 4 ** k
            new_idx = [0] * dim
            new_sgn = [1] * dim
            for st in range(dim):
                digits = [(st >> (2 * (k - 1 - p))) & 3 for p in range(k)]
                sgn = 1
                ndigits = list(digits)
                for p in range(k):
                    x, y = patch_index_to_xy(supp[p])
                    p_odd = (x + y) & 1
                    d = digits[p]
                    if mode == "RX" and p_odd == 0 and d == 0:
                        sgn = -sgn
                    elif mode == "RY" and p_odd == 1 and d == 0:
                        sgn = -sgn
                    elif mode == "Z":
                        if d == 0:
                            sgn = -sgn
                        elif d == 1:
                            ndigits[p] = 3
                        elif d == 3:
                            ndigits[p] = 1
                nst = 0
                for p in order:
                    nst = (nst << 2) | ndigits[p]
                new_idx[st] = nst
                new_sgn[st] = sgn

            acc = out[key]
            for (r, c), v in mat.items():
                acc[(new_idx[r], new_idx[c])] += v * new_sgn[r] * new_sgn[c]
        return {
            k: {rc: v for rc, v in acc.items() if v != 0}
            for k, acc in out.items()
            if any(acc.values())
        }

    for mode in ("RX", "RY", "Z"):
        TC = transform_C(mode)
        if TC != C:
            raise ValueError(f"Cluster operator C is not invariant under {mode}")
        print(f"PASS: U_{mode} C U_{mode}^T == C EXACTLY!")


# =============================================================================
# 5. Check 3c: Exact Rational Verification of Huber et al. (2024) Comparison
# =============================================================================
def check_huber_2024():
    print("\n=== CHECK 3c: Exact Rational Verification of Huber et al. (2024) Eqs. (17) & (24) ===")
    g = Fraction(30, 47)
    e_feas = Fraction(-1, 4) - g / 4
    require(e_feas == Fraction(-77, 188), "Huber feasible energy mismatch")
    imp = Fraction(-3, 8) - e_feas
    require(imp == Fraction(13, 376), "Huber improvement mismatch")

    x_dimer = Fraction(-1, 2)
    x_other = [Fraction(1, 4), Fraction(5, 8), Fraction(1, 2)]
    triples = []
    for i in range(3):
        for j in range(i, 3):
            for k in range(j, 3):
                triples.append((x_other[i], x_other[j], x_other[k]))
    for i in range(3):
        for j in range(i, 3):
            triples.append((x_dimer, x_other[i], x_other[j]))
    require(len(triples) == 16, "Expected 16 triple types")

    min_slack_c1_lo = None
    min_slack_c1_hi = None
    min_slack_c2 = None
    for (a, b, c) in triples:
        s = a + b + c
        lhs2 = (a * a + b * b + c * c) - 2 * (a * b + a * c + b * c) + 2 * s
        if not (Fraction(0) <= s <= Fraction(3)):
            raise ValueError(f"C1 failed on {(a, b, c)}")
        if lhs2 > Fraction(3):
            raise ValueError(f"C2 failed on {(a, b, c)}")
        min_slack_c1_lo = s if min_slack_c1_lo is None else min(min_slack_c1_lo, s)
        min_slack_c1_hi = (3 - s) if min_slack_c1_hi is None else min(min_slack_c1_hi, 3 - s)
        min_slack_c2 = (3 - lhs2) if min_slack_c2 is None else min(min_slack_c2, 3 - lhs2)
    print("PASS Eq.(17)/(24) triangle constraints on all 16 allowed triple types!")
    print(f"      min slacks: sum>=0: {min_slack_c1_lo}, 3-sum>=0: {min_slack_c1_hi}, 3-quad>=0: {min_slack_c2}")

    for L in (4, 6, 8):
        N = L * L
        sites = [(a, b) for a in range(L) for b in range(L)]
        site_idx = {s: idx for idx, s in enumerate(sites)}
        dimers = []
        site_to_d = {}
        for i in range(L):
            for j in range(L):
                if (i + j) % 2 == 0:
                    if i % 2 == 0:
                        s1, s2 = ((i + 1) % L, (j + 1) % L), (i, j)
                    else:
                        s1, s2 = ((i + 1) % L, j), (i, (j + 1) % L)
                    d_id = len(dimers)
                    dimers.append((site_idx[s1], site_idx[s2], i, j))
                    site_to_d[s1] = (d_id, 1)
                    site_to_d[s2] = (d_id, 2)

        arrows = []
        for src_id, (s1, s2, i, j) in enumerate(dimers):
            if i % 2 == 0:
                tips = [((i + 1) % L, j), (i, (j + 1) % L)]
            else:
                tips = [(i, j), ((i + 1) % L, (j + 1) % L)]
            for t in tips:
                tgt_id, which = site_to_d[t]
                if tgt_id == src_id:
                    raise ValueError(f"Self-arrow detected at L={L}")
                arrows.append((src_id, tgt_id, which))

        M_sum = [[Fraction(0)] * N for _ in range(N)]

        def add_outer(vec, coeff):
            nz = [(idx, val) for idx, val in vec.items() if val != 0]
            for i1, v1 in nz:
                for i2, v2 in nz:
                    M_sum[i1][i2] += coeff * v1 * v2

        for src_id, tgt_id, which in arrows:
            a_s, b_s, _, _ = dimers[src_id]
            a_t, b_t, _, _ = dimers[tgt_id]
            sgn = -1 if which == 1 else 1
            v1 = defaultdict(Fraction)
            v1[a_s] += 1
            v1[b_s] += 1
            v1[a_t] += -1 + 3 * sgn
            v1[b_t] += -1 - 3 * sgn
            add_outer(v1, Fraction(1, 8))

            v2 = defaultdict(Fraction)
            v2[a_t] += 1
            v2[b_t] -= 1
            add_outer(v2, Fraction(1, 8))

        M_target = [[Fraction(0)] * N for _ in range(N)]
        for idx in range(N):
            M_target[idx][idx] = Fraction(3)
        for a_s, b_s, _, _ in dimers:
            M_target[a_s][b_s] = Fraction(-2)
            M_target[b_s][a_s] = Fraction(-2)
        for src_id, tgt_id, which in arrows:
            a_s, b_s, _, _ = dimers[src_id]
            a_t, b_t, _, _ = dimers[tgt_id]
            tip = a_t if which == 1 else b_t
            partner = b_t if which == 1 else a_t
            for s in (a_s, b_s):
                M_target[s][tip] = Fraction(-1, 2)
                M_target[tip][s] = Fraction(-1, 2)
                M_target[s][partner] = Fraction(1, 4)
                M_target[partner][s] = Fraction(1, 4)

        if M_sum != M_target:
            raise ValueError(f"Huber PSD matrix mismatch at L={L}")

        if L in (4, 6):
            cnt_triples = 0
            for i in range(N):
                for j in range(i + 1, N):
                    xij = (M_target[i][j] + 1) / 2
                    for k in range(j + 1, N):
                        xik = (M_target[i][k] + 1) / 2
                        xjk = (M_target[j][k] + 1) / 2
                        s = xij + xik + xjk
                        q = (
                            (xij * xij + xik * xik + xjk * xjk)
                            - 2 * (xij * xik + xij * xjk + xik * xjk)
                            + 2 * s
                        )
                        if not (Fraction(0) <= s <= Fraction(3) and q <= Fraction(3)):
                            raise ValueError(f"Huber triple failed at L={L} ({i},{j},{k})")
                        cnt_triples += 1
            print(f"PASS Huber PSD Gram sum + ALL {cnt_triples} triples verified on L = {L} ({N} spins)!")
        else:
            print(f"PASS Huber PSD Gram sum verified on L = {L} ({N} spins)!")

    print("PASS Huber et al. (2024) comparison at g = 30/47:")
    print(f"      Explicit SOS-certified feasible point has energy = {e_feas} = {float(e_feas):.8f} per site.")
    print(f"      Relaxed minimum <= -77/188; certified dimer bound -3/8 beats it by >= {imp} = {float(imp):.8f} per site!")


# =============================================================================
# 6. Hostile Negative Control on Tiling Perturbation
# =============================================================================
def check_negative_control_tiling(witness, ops):
    print("\n=== CHECK 4 (Negative Control #1): Tiling Identity Perturbation Rejection ===")
    w_bad = copy.deepcopy(witness)
    w_bad["blocks"][0][1][0][2] += 1
    ok, msg = check_infinite_lattice_tiling(w_bad, ops, verbose=False)
    require(not ok, "Negative control failed: perturbed witness block entry should be rejected")
    print(f"PASS Negative Control #1a (block entry +1): REJECTED -> {msg}")

    w_bad2 = copy.deepcopy(witness)
    w_bad2["exchange"] += 1
    ok2, msg2 = check_infinite_lattice_tiling(w_bad2, ops, verbose=False)
    require(not ok2, "Negative control failed: perturbed exchange should be rejected")
    print(f"PASS Negative Control #1b (exchange +1): REJECTED -> {msg2}")


# =============================================================================
# 7. Self-test for I/O, JSON, path, ORCID, .git, and release integrity
# =============================================================================
def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Self-test expected ValueError for {label}, but call succeeded")


def run_selftest(repo_root):
    print("=== RUNNING SELF-TEST SUITE ===")
    # 1. Strict int / bool rejection
    require_exact_int(42, "ok_int")
    _expect_raises(lambda: require_exact_int(True, "bool_true"), "bool True rejected")
    _expect_raises(lambda: require_exact_int(False, "bool_false"), "bool False rejected")

    # 2. Strict text & JSON parser tests
    _expect_raises(lambda: decode_strict_utf8_text(b"\xef\xbb\xbf{}\n", "bom"), "UTF-8 BOM")
    _expect_raises(lambda: decode_strict_utf8_text(b"{}\r\n", "crlf"), "CR byte")
    _expect_raises(lambda: decode_strict_utf8_text(b"{}\x00\n", "nul"), "NUL byte")
    _expect_raises(lambda: decode_strict_utf8_text(b"{}", "nolf", require_trailing_lf=True), "missing LF")
    _expect_raises(lambda: decode_strict_utf8_text("{}\u2028\n".encode("utf-8"), "lsep"), "U+2028")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":1,"a":2}\n', "dup"), "duplicate keys")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":-0}\n', "negzero_int"), "-0 integer")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":-0.0}\n', "negzero_flt", allow_floats=True), "-0.0 float")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":1e500}\n', "overflow", allow_floats=True), "float overflow")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":1e-500}\n', "underflow", allow_floats=True), "float underflow")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":NaN}\n', "nan"), "NaN constant")
    _expect_raises(lambda: parse_strict_json_bytes(b'{"a":"\\uD800"}\n', "surr"), "JSON surrogate")
    _expect_raises(lambda: dumps_strict_json({"x": float("nan")}), "dumps NaN rejected")

    # 3. ORCID ISO 7064 MOD 11-2 validation
    validate_orcid("0009-0002-3379-4540")
    _expect_raises(lambda: validate_orcid("0009-0002-3379-4541"), "bad ORCID checksum")
    _expect_raises(lambda: validate_orcid("\u0660009-0002-3379-4540"), "non-ASCII ORCID")

    # 4. Git ref validation
    validate_git_ref_name("refs/heads/main")
    _expect_raises(lambda: validate_git_ref_name("refs/heads/invalid."), "trailing dot ref")
    _expect_raises(lambda: validate_git_ref_name("refs/heads/.hidden"), "leading dot ref")
    _expect_raises(lambda: validate_git_ref_name("refs/heads/a..b"), "double dot ref")
    _expect_raises(lambda: validate_git_ref_name("refs/heads/main.lock"), ".lock ref")

    # 5. Isolated temp directory path, FIFO, symlink, and .git negative tests
    with tempfile.TemporaryDirectory(prefix="ss_audit_st_") as td:
        td_path = resolve_safe_path(td, expect_dir=True)
        reg = td_path / "sample.txt"
        reg.write_bytes(b"ok\n")
        sub = td_path / "sub"
        sub.mkdir()
        sym = td_path / "sym_dir"
        os.symlink(str(sub), str(sym))
        fifo_path = td_path / "pipe.fifo"
        os.mkfifo(str(fifo_path))

        # Trailing slash, /., file/.., sym/.., and FIFO rejections
        _expect_raises(lambda: resolve_safe_path(str(reg) + "/", expect_dir=False), "file/")
        _expect_raises(lambda: resolve_safe_path(str(reg) + "/.", expect_dir=False), "file/.")
        _expect_raises(lambda: resolve_safe_path(str(reg) + "/../sample.txt", expect_dir=False), "file/../sample.txt")
        _expect_raises(lambda: resolve_safe_path(str(sym) + "/../sample.txt", expect_dir=False), "sym/../sample.txt")
        _expect_raises(lambda: read_regular_file_bytes(str(fifo_path)), "FIFO non-blocking reject")

        # Subprocess test propagating -B and -O/-OO on an isolated repo copy
        repo_copy = td_path / "repo_copy"
        shutil.copytree(str(repo_root), str(repo_copy), symlinks=True)
        # Verify copy passes clean
        verify_release_integrity(repo_copy)

        # Negative .git tests on repo_copy
        if (repo_copy / ".git").is_dir():
            bad_ref = repo_copy / ".git" / "refs" / "heads" / "invalid."
            bad_ref.write_bytes(b"0" * 40 + b"\n")
            _expect_raises(lambda: validate_git_directory(repo_copy / ".git"), ".git/refs/heads/invalid.")
            bad_ref.unlink()

            bad_pack = repo_copy / ".git" / "objects" / "pack" / "unrelated.txt"
            bad_pack.write_bytes(b"bad\n")
            _expect_raises(lambda: validate_git_directory(repo_copy / ".git"), ".git/objects/pack/unrelated.txt")
            bad_pack.unlink()

            bad_info = repo_copy / ".git" / "objects" / "info" / "unrelated.txt"
            bad_info.write_bytes(b"bad\n")
            _expect_raises(lambda: validate_git_directory(repo_copy / ".git"), ".git/objects/info/unrelated.txt")
            bad_info.unlink()

            # Re-check clean after removing injected artifacts
            validate_git_directory(repo_copy / ".git")

        # Negative .zenodo.json schema test
        bad_zenodo = repo_copy / ".zenodo.json"
        orig_zenodo = bad_zenodo.read_bytes()
        validate_zenodo_metadata_bytes(orig_zenodo)
        bad_zenodo.write_bytes(b'{"extra":1}\n')
        _expect_raises(lambda: validate_zenodo_metadata_bytes(bad_zenodo.read_bytes()), "bad .zenodo.json schema")
        bad_zenodo.write_bytes(orig_zenodo)

        # Negative immutable file tamper even if SHA256SUMS is refreshed
        readme_p = repo_copy / "README.md"
        readme_p.write_bytes(readme_p.read_bytes() + b"\n")
        _expect_raises(lambda: verify_release_integrity(repo_copy), "tampered README.md rejected")

        # Subprocess invocation with propagated -B and -O/-OO flags
        cmd = [sys.executable, *python_subproc_flags(), str(repo_root / "verification" / "audit_1_tiling_su2_huber.py")]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise ValueError(f"Subprocess verification failed: {proc.stderr or proc.stdout}")

    print("PASS: All self-tests passed!")


# =============================================================================
# 8. CLI entrypoint (raw str args preserved before Path construction)
# =============================================================================
def _parse_cli(argv):
    raw_witness = None
    raw_repo_root = None
    selftest = False
    i = 0
    n = len(argv)
    while i < n:
        arg = argv[i]
        if arg == "--selftest":
            selftest = True
            i += 1
        elif arg == "--repo-root":
            if i + 1 >= n:
                raise ValueError("--repo-root requires a path argument")
            raw_repo_root = argv[i + 1]
            i += 2
        elif arg.startswith("--repo-root="):
            raw_repo_root = arg[len("--repo-root="):]
            i += 1
        elif arg == "--witness":
            if i + 1 >= n:
                raise ValueError("--witness requires a path argument")
            raw_witness = argv[i + 1]
            i += 2
        elif arg.startswith("--witness="):
            raw_witness = arg[len("--witness="):]
            i += 1
        elif arg.startswith("-"):
            raise ValueError(f"Unknown option: {arg!r}")
        else:
            if raw_witness is not None:
                raise ValueError(f"Unexpected extra positional argument: {arg!r}")
            raw_witness = arg
            i += 1
    return raw_repo_root, raw_witness, selftest


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    raw_repo_root, raw_witness, selftest = _parse_cli(argv)

    if raw_repo_root is None:
        default_root_str = os.path.dirname(_SCRIPT_DIR)
        repo_root = resolve_safe_path(default_root_str, expect_dir=True)
    else:
        repo_root = resolve_safe_path(raw_repo_root, expect_dir=True)

    if selftest:
        run_selftest(repo_root)
        return

    canonical_witness = repo_root / "witnesses" / "witness.json"
    if raw_witness is None:
        raw_witness = str(canonical_witness)

    witness_path, witness_bytes, _ = read_regular_file_bytes(raw_witness)
    try:
        cw_st = os.lstat(str(canonical_witness))
    except OSError:
        cw_st = None
    is_canonical_witness = (
        cw_st is not None
        and not stat.S_ISLNK(cw_st.st_mode)
        and stat.S_ISREG(cw_st.st_mode)
        and os.path.samefile(str(witness_path), str(canonical_witness))
    )

    bytes_cache = {}
    if is_canonical_witness:
        bytes_cache["witnesses/witness.json"] = witness_bytes

    witness = parse_strict_json_bytes(
        witness_bytes,
        str(witness_path),
        require_trailing_lf=False,
        allow_floats=False,
    )
    u, e, blocks = validate_witness_schema(witness, label=str(witness_path))
    g = Fraction(e, u)
    require(g == Fraction(30, 47), f"Unexpected witness coupling ratio g = {g}")

    n_blocks = len(blocks)
    n_entries = sum(len(entries) for _, entries in blocks)
    print(f"Loaded {witness_path}: unit = {u}, exchange = {e}, g = {g}, blocks = {n_blocks}, entries = {n_entries}")

    # Semantic / mathematical verification runs FIRST
    ops = build_single_dimer_operators()
    check_blocks_algebra(witness, ops)
    ok, msg = check_infinite_lattice_tiling(witness, ops, verbose=True)
    require(ok, msg)
    check_periodic_tori(witness, ops, sizes=(6, 8, 10))
    check_cluster_symmetries(witness)
    check_huber_2024()
    check_negative_control_tiling(witness, ops)

    # Post-semantic release integrity (inventory, .git, .zenodo.json, SHA256SUMS, immutable digests)
    if is_canonical_witness:
        print("\n=== CHECK 5: Post-Semantic Release Integrity ===")
        verify_release_integrity(
            repo_root,
            bytes_cache=bytes_cache,
            allow_missing_canonical_figure=False,
            validate_png=True,
        )
        print(
            f"PASS: Inventory, .git, .zenodo.json (ORCID ISO 7064 MOD 11-2), SHA256SUMS, "
            f"and {len(IMMUTABLE_RELEASE_SHA256)} pinned immutable digests verified!"
        )

    print("\nALL PART 1 EXACT ALGEBRAIC CHECKS PASSED!")


if __name__ == "__main__":
    main()
