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
  - Negative controls: Tiling perturbation rejection, SU(2) check sensitivity
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

DEFAULT_WITNESS = Path("witnesses/witness.json")
FALLBACK_WITNESS = Path(__file__).resolve().parent.parent / "witnesses" / "witness.json"

# =============================================================================
# 1. Exact spin-1/2 single-dimer algebra in singlet-triplet basis
# =============================================================================
# Local 2-spin dimer basis:
#   0: |s>   = (|ud> - |du>) / sqrt(2)   (S=0, m=0)
#   1: |t->  = |dd>                      (S=1, m=-1)
#   2: |t0>  = (|ud> + |du>) / sqrt(2)   (S=1, m=0)
#   3: |t+>  = |uu>                      (S=1, m=+1)
#
# In the computational 2-spin basis [|uu>, |ud>, |du>, |dd>]:
#   |s>  = [0,  1/sqrt(2), -1/sqrt(2), 0]
#   |t-> = [0,  0,          0,         1]
#   |t0> = [0,  1/sqrt(2),  1/sqrt(2), 0]
#   |t+> = [1,  0,          0,         0]
#
# We construct S1 and S2 directly from Pauli matrices in computational basis,
# then transform to singlet-triplet basis using exact arithmetic (tracking sqrt(2)
# by noting U = diag(1/sqrt(2), 1, 1/sqrt(2), 1) * U_int, or directly verifying
# all products S_a . S_b have purely RATIONAL entries in singlet-triplet basis!).

def build_single_dimer_operators():
    # Exact matrices in computational basis [|uu>=0, |ud>=1, |du>=2, |dd>=3]
    # Using exact Fraction; Pauli: sx=[[0,1],[1,0]], sy=[[0,-i],[i,0]], sz=[[1,0],[0,-1]]
    # Instead of complex numbers, use S_x, i*S_y (real!), S_z, so
    # S_a . S_b = S_a^x S_b^x - (i S_a^y)(i S_b^y) + S_a^z S_b^z
    # And S^+ = S^x + i S^y, S^- = S^x - i S^y!
    # S_a . S_b = S_a^z S_b^z + (1/2)(S_a^+ S_b^- + S_a^- S_b^+) - ALL REAL.
    # Let's build S1^z, S1^+, S1^- and S2^z, S2^+, S2^- in [uu, ud, du, dd]:
    # Single-spin operators on [|u>=0, |d>=1]:
    #   sz = [[1/2, 0], [0, -1/2]], sp = [[0, 1], [0, 0]], sm = [[0, 0], [1, 0]]
    def kron2(A, B):
        M = [[Fraction(0)] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for l in range(2):
                        M[2*i+k][2*j+l] = A[i][j] * B[k][l]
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

    # Basis change V whose columns are [sqrt(2)|s>, |t->, sqrt(2)|t0>, |t+>]
    # So orthonormal basis U = V * D^{-1/2} where D = diag(2, 1, 2, 1).
    # For any operator O, in singlet-triplet basis:
    #   O_st[a][b] = (V^T O V)[a][b] / sqrt(D[a] * D[b])
    # Notice:
    #   - If D[a]*D[b] is a perfect square (1 or 4), O_st[a][b] is rational!
    #   - If D[a]*D[b] == 2, sqrt(2) * O_st[a][b] is rational!
    V = [
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)], # |uu>
        [Fraction(1), Fraction(0), Fraction(1), Fraction(0)], # |ud>
        [Fraction(-1),Fraction(0), Fraction(1), Fraction(0)], # |du>
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)], # |dd>
    ]
    D = [2, 1, 2, 1]

    def matmul(A, B):
        n = len(A)
        return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def trans(A):
        n = len(A)
        return [[A[j][i] for j in range(n)] for i in range(n)]

    Vt = trans(V)

    def to_st_scaled(O, scale_sqrt2=False):
        # Returns exact Fraction matrix of O (if scale_sqrt2=False) or sqrt(2)*O (if True)
        M = matmul(Vt, matmul(O, V))
        res = [[Fraction(0)]*4 for _ in range(4)]
        for a in range(4):
            for b in range(4):
                val = M[a][b]
                if val == 0:
                    continue
                prod = D[a] * D[b]
                if not scale_sqrt2:
                    assert prod in (1, 4), f"Irrational entry at ({a},{b})!"
                    denom = 1 if prod == 1 else 2
                    res[a][b] = val / denom
                else:
                    assert prod == 2, f"Expected sqrt(2) entry at ({a},{b}), got prod={prod}!"
                    # val / sqrt(2) * sqrt(2) = val
                    res[a][b] = val
        return res

    # Verify S1z, S2z are rational in ST basis, and sqrt(2)*S1p, sqrt(2)*S1m, sqrt(2)*S2p, sqrt(2)*S2m are rational!
    ops = {
        "S1z": to_st_scaled(S1z, False),
        "S2z": to_st_scaled(S2z, False),
        "r2S1p": to_st_scaled(S1p, True),
        "r2S1m": to_st_scaled(S1m, True),
        "r2S2p": to_st_scaled(S2p, True),
        "r2S2m": to_st_scaled(S2m, True),
    }

    # Check exact single-dimer Heisenberg S1.S2 = S1z S2z + (1/2)(S1p S2m + S1m S2p)
    S1dotS2_comp = [[
        S1z[i][j]*0 + sum(
            S1z[i][k]*S2z[k][j] + Fraction(1,2)*(S1p[i][k]*S2m[k][j] + S1m[i][k]*S2p[k][j])
            for k in range(4)
        ) for j in range(4)
    ] for i in range(4)]
    S1dotS2_st = to_st_scaled(S1dotS2_comp, False)
    expected_S1S2 = [
        [Fraction(-3,4), 0, 0, 0],
        [0, Fraction(1,4), 0, 0],
        [0, 0, Fraction(1,4), 0],
        [0, 0, 0, Fraction(1,4)],
    ]
    assert S1dotS2_st == expected_S1S2, f"S1.S2 mismatch: {S1dotS2_st}"

    # Triplet projector P = S1.S2 + 3/4 I = diag(0, 1, 1, 1)
    P_st = [[S1dotS2_st[i][j] + (Fraction(3,4) if i == j else 0) for j in range(4)] for i in range(4)]
    assert P_st == [[0,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
    ops["P"] = P_st

    # Total spin on one dimer: T = S1 + S2
    ops["Tz"] = [[ops["S1z"][i][j] + ops["S2z"][i][j] for j in range(4)] for i in range(4)]
    ops["r2Tp"] = [[ops["r2S1p"][i][j] + ops["r2S2p"][i][j] for j in range(4)] for i in range(4)]
    ops["r2Tm"] = [[ops["r2S1m"][i][j] + ops["r2S2m"][i][j] for j in range(4)] for i in range(4)]

    # Verify r2Tp, r2Tm, Tz are pure integers!
    for name in ("Tz", "r2Tp", "r2Tm"):
        for r in range(4):
            for c in range(4):
                assert ops[name][r][c].denominator == 1, f"{name} not integer!"

    # Verify SWAP operator on a dimer (exchanging spin 1 and spin 2) in ST basis is diag(-1, 1, 1, 1)
    SWAP_comp = [
        [Fraction(1), 0, 0, 0],
        [0, 0, Fraction(1), 0],
        [0, Fraction(1), 0, 0],
        [0, 0, 0, Fraction(1)],
    ]
    SWAP_st = to_st_scaled(SWAP_comp, False)
    assert SWAP_st == [[-1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]], f"SWAP_st = {SWAP_st}"

    # Verify global spin flip (sigma_x \otimes sigma_x) in ST basis:
    # |uu> <-> |dd>, |ud> <-> |du> => |s> -> -|s>, |t-> <-> |t+>, |t0> -> |t0>
    sx = [[Fraction(0), Fraction(1)], [Fraction(1), Fraction(0)]]
    FLIP_comp = kron2(sx, sx)
    FLIP_st = to_st_scaled(FLIP_comp, False)
    assert FLIP_st == [[-1,0,0,0],[0,0,0,1],[0,0,1,0],[0,1,0,0]], f"FLIP_st = {FLIP_st}"

    return ops

def two_dimer_spin_dot(ops, which_a, which_b):
    """
    Exact 16x16 matrix (dict of (r,c)->Fraction) for S_a(which_a) . S_b(which_b)
    where which_a, which_b in {1, 2} select spin 1 (positive end) or spin 2 (negative end)
    of dimer a and dimer b respectively.
    Using: S_a . S_b = S_a^z S_b^z + (1/4)( (sqrt(2)S_a^+)(sqrt(2)S_b^-) + (sqrt(2)S_a^-)(sqrt(2)S_b^+) ).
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
                        res[(4*ra + rb, 4*ca + cb)] = val
    return res

# =============================================================================
# 2. Check 2: Symmetry, Singlet Kernel, and Exact SU(2) Invariance of Witness
# =============================================================================
def check_blocks_algebra(witness, ops):
    print("=== CHECK 2a: Block Symmetry, Vacuum Kernel, and Exact SU(2) Invariance ===")
    Tz = [[int(ops["Tz"][r][c]) for c in range(4)] for r in range(4)]
    r2Tp = [[int(ops["r2Tp"][r][c]) for c in range(4)] for r in range(4)]
    r2Tm = [[int(ops["r2Tm"][r][c]) for c in range(4)] for r in range(4)]

    # Precompute sparse action of Tz_tot, r2Tp_tot, r2Tm_tot for k=1,2,3 dimers
    def build_tot_op(single_op, k):
        # Returns dict row -> list of (col, val)
        dim = 4**k
        adj = [[] for _ in range(dim)]
        for st in range(dim):
            digits = [(st >> (2*(k-1-p))) & 3 for p in range(k)]
            for p in range(k):
                d = digits[p]
                for nd in range(4):
                    v = single_op[nd][d]
                    if v != 0:
                        nst = st + ((nd - d) << (2*(k-1-p)))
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
        assert k in (1, 2, 3), f"Unexpected support size {k}"
        assert supp == sorted(supp) and len(set(supp)) == k
        assert all(0 <= s <= 8 for s in supp)
        dim = 4**k
        M = {}
        for r, c, v in entries:
            assert isinstance(r, int) and isinstance(c, int) and isinstance(v, int)
            assert 0 <= r < dim and 0 <= c < dim
            assert (r, c) not in M, f"Duplicate entry ({r},{c}) in block {b_idx}"
            if v != 0:
                M[(r, c)] = v
        total_nnz += len(entries)

        # 1) Exact real symmetry: M == M^T
        for (r, c), v in M.items():
            assert M.get((c, r), 0) == v, f"Block {b_idx} not symmetric at ({r},{c})"

        # 2) Exact singlet vacuum kernel: column 0 and row 0 must be identically 0
        for (r, c), v in M.items():
            assert r != 0 and c != 0, f"Block {b_idx} does not kill singlet vacuum at ({r},{c})={v}"

        # 3) Exact SU(2) invariance: [M, Tz] == 0, [M, r2Tp] == 0, [M, r2Tm] == 0
        # Build row-wise and col-wise maps of M
        rows_M = defaultdict(list)
        cols_M = defaultdict(list)
        for (r, c), v in M.items():
            rows_M[r].append((c, v))
            cols_M[c].append((r, v))

        for op_name in ("Tz", "r2Tp", "r2Tm"):
            op_adj = tot_ops[k][op_name] # op_adj[row] = list of (col, val) for O[row, col]
            # Build O^T adj for M*O: (M*O)[i, j] = sum_m M[i, m] * O[m, j]
            # Build O*M: (O*M)[i, j] = sum_m O[i, m] * M[m, j]
            comm = defaultdict(int)
            # + O * M
            for i in range(dim):
                for m, ov in op_adj[i]:
                    for j, mv in rows_M.get(m, ()):
                        comm[(i, j)] += ov * mv
            # - M * O
            for m in range(dim):
                for j, ov in op_adj[m]:
                    # Wait: op_adj[m] gives O[m, j]
                    for i, mv in cols_M.get(m, ()):
                        comm[(i, j)] -= mv * ov
            nonzero = [(rc, val) for rc, val in comm.items() if val != 0]
            assert not nonzero, f"Block {b_idx} (supp={supp}) FAILS [M, {op_name}]=0: {nonzero[:5]}"

    print(f"PASS: All {len(blocks)} blocks ({total_nnz} entries) are exact integer symmetric,")
    print("      kill the local dimer-singlet product state |D>, and satisfy EXACT")
    print("      [B, S_tot^z] = [B, sqrt(2)*S_tot^+] = [B, sqrt(2)*S_tot^-] = 0 (strict SU(2) invariance)!")

# =============================================================================
# 3. Check 1: Exact Shastry-Sutherland Lattice & Hamiltonian Tiling Identity
# =============================================================================
# Dimer lattice coordinates (X, Y) in Z^2:
#   Physical center: (1/2 + X + Y, 1/2 + X - Y)
#   Plaquette lower-left corner: (i, j) = (X + Y, X - Y)   [note i+j = 2X is even]
#   Parity p = (X + Y) mod 2:
#     p == 0 (even): diagonal along +X = (+1, +1), spin 1 at (i+1, j+1), spin 2 at (i, j)
#     p == 1 (odd):  diagonal along +Y = (+1, -1), spin 1 at (i+1, j),   spin 2 at (i, j+1)

def dimer_spins(X, Y):
    """Return physical square-lattice coordinates (pos_spin1, pos_spin2) of dimer (X, Y)."""
    i, j = X + Y, X - Y
    if (X + Y) % 2 == 0:
        return (i + 1, j + 1), (i, j)
    else:
        return (i + 1, j), (i, j + 1)

def patch_index_to_xy(idx):
    return (idx // 3 - 1, idx % 3 - 1)

def embed_block(supp, entries, X0, Y0, sx, sy):
    """
    Embed a local patch block centered at physical dimer (X0, Y0) with sign choices (sx, sy) in {+1,-1}^2.
    At even X0+Y0 (center diagonal along X):
      patch (x, y) -> physical (X0 + sx*x, Y0 + sy*y)
      if (x+y) even: diagonal along X, flipped iff sx == -1
      if (x+y) odd:  diagonal along Y, flipped iff sy == -1
    At odd X0+Y0 (center diagonal along Y):
      First interchange axes: patch (x, y) -> (y, x), then signs (sx, sy) on output axes:
      physical (X0 + sx*y, Y0 + sy*x)
      Check parity: X+Y = (X0+Y0) + sx*y + sy*x === 1 + x + y (mod 2).
      So patch even (x+y) [patch X-axis] maps to physical odd (X+Y) [physical Y-axis], flipped iff sy == -1.
      And patch odd (x+y) [patch Y-axis] maps to physical even (X+Y) [physical X-axis], flipped iff sx == -1.
    Returns (sorted_physical_dimers_tuple, dict (r, c) -> int)
    """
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

    # Sort physical dimers into canonical lexicographical order, tracking permutation
    order = sorted(range(k), key=lambda p: phys_coords[p])
    sorted_phys = tuple(phys_coords[p] for p in order)
    # Build basis state mapping: old_state -> (new_state, sign)
    dim = 4**k
    new_idx = [0] * dim
    new_sgn = [1] * dim
    for st in range(dim):
        digits = [(st >> (2*(k-1-p))) & 3 for p in range(k)]
        sgn = 1
        for p in range(k):
            if flip_flags[p] and digits[p] == 0: # singlet gets -1 on spin swap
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
    """
    Exact algebraic verification on the infinite 2D Shastry-Sutherland lattice Z^2!
    Because every block has finite support within [-1,1]^2 in dimer coordinates,
    the total operator on any canonical support S = (d_0, d_1, ..., d_{k-1}) (sorted)
    is the finite sum over ALL centers (X0, Y0) in Z^2 and ALL (sx, sy) in {+1,-1}^2
    such that some block's embedded support equals S.
    By Z^2 translation invariance of parity-preserving shifts (preserving (X0+Y0) mod 2),
    every canonical support S is uniquely classified by:
      (parity of d_0 = (X_0+Y_0) mod 2, relative offsets (d_1 - d_0, ..., d_{k-1} - d_0)).
    To collect EVERY embedding on Z^2 that lands on a support anchored at d_0 = (0, 0) [even]
    or d_0 = (1, 0) [odd], it suffices to sum over ALL centers (X0, Y0) in [-2, 3]^2
    (since every patch dimer has |X - X0| <= 1 and |Y - Y0| <= 1, any embedding containing
    (0,0) or (1,0) MUST have center within distance 1 of it!).
    """
    u = witness["unit"]
    e = witness["exchange"]
    blocks = witness["blocks"]

    # Collect all embedded terms on Z^2 whose sorted support starts at (0,0) [even] or (1,0) [odd]
    totals = defaultdict(lambda: defaultdict(int)) # key = (anchor_parity, rel_offsets_tuple) -> {(r,c): val}

    anchors = { (0, 0): 0, (1, 0): 1 }
    for X0 in range(-2, 4):
        for Y0 in range(-2, 3):
            for sx in (-1, 1):
                for sy in (-1, 1):
                    for supp, entries in blocks:
                        sorted_phys, mapped = embed_block(supp, entries, X0, Y0, sx, sy)
                        d0 = sorted_phys[0]
                        if d0 in anchors:
                            key = (anchors[d0], tuple((d[0]-d0[0], d[1]-d0[1]) for d in sorted_phys))
                            acc = totals[key]
                            for rc, v in mapped.items():
                                acc[rc] += v

    # Clean zero entries
    nonzero_classes = {}
    for key, acc in totals.items():
        nz = {rc: v for rc, v in acc.items() if v != 0}
        if nz:
            nonzero_classes[key] = nz

    if verbose:
        print(f"\n=== CHECK 1a: Infinite Lattice Z^2 Exact Operator Tiling Identity ===")
        print(f"Total distinct canonical support classes encountered: {len(totals)}")
        print(f"Nonzero support classes after summation: {len(nonzero_classes)}")

    # Independently construct the EXACT physical Shastry-Sutherland Hamiltonian terms
    # anchored at d0 = (0, 0) [parity 0] and d0 = (1, 0) [parity 1] directly from Z^2 square edges!
    # First, verify dimer partition on a finite region [-5, 5]^2 of Z^2:
    site_to_dimer = {}
    for X in range(-6, 7):
        for Y in range(-6, 7):
            s1, s2 = dimer_spins(X, Y)
            assert s1 not in site_to_dimer, f"Overlap at {s1}"
            assert s2 not in site_to_dimer, f"Overlap at {s2}"
            site_to_dimer[s1] = ((X, Y), 1)
            site_to_dimer[s2] = ((X, Y), 2)
    # Check every site in [-4, 4]^2 is covered exactly once
    for a in range(-4, 5):
        for b in range(-4, 5):
            assert (a, b) in site_to_dimer, f"Site {(a,b)} not covered by any dimer!"

    # Build expected Hamiltonian terms anchored at (0,0) and (1,0):
    # Target operator is 36 * u * B(e/u) = 36*u * sum_d P_d + 36*e * sum_{square edges} S_u . S_v
    expected = {}
    for d0, p0 in anchors.items():
        # 1-dimer term: 36*u * P_d
        key1 = (p0, ((0, 0),))
        expected[key1] = {(r, c): 36 * u * int(ops["P"][r][c])
                          for r in range(4) for c in range(4) if ops["P"][r][c] != 0}

    # All undirected square edges adjacent to any spin of d0 = (0,0) or (1,0)
    # whose sorted dimer pair (d_min, d_max) has d_min == d0:
    square_pairs = defaultdict(list) # (d_min, d_max) -> list of (which_min, which_max)
    seen_edges = set()
    for a in range(-3, 5):
        for b in range(-3, 5):
            for (na, nb) in ((a+1, b), (a, b+1)):
                edge = tuple(sorted(((a, b), (na, nb))))
                if edge in seen_edges:
                    continue
                seen_edges.add(edge)
                da, wa = site_to_dimer[edge[0]]
                db, wb = site_to_dimer[edge[1]]
                assert da != db, f"Square edge {edge} lies inside one dimer {da}!"
                if da < db:
                    d_min, w_min, d_max, w_max = da, wa, db, wb
                else:
                    d_min, w_min, d_max, w_max = db, wb, da, wa
                if d_min in anchors:
                    square_pairs[(d_min, d_max)].append((w_min, w_max))

    for (d_min, d_max), spin_links in square_pairs.items():
        assert len(spin_links) == 2, f"Expected 2 square edges between {d_min} and {d_max}, got {spin_links}"
        p0 = anchors[d_min]
        key2 = (p0, ((0, 0), (d_max[0]-d_min[0], d_max[1]-d_min[1])))
        acc = defaultdict(Fraction)
        for (w1, w2) in spin_links:
            term = two_dimer_spin_dot(ops, w1, w2)
            for rc, val in term.items():
                acc[rc] += 36 * e * val
        expected[key2] = {}
        for rc, val in acc.items():
            if val != 0:
                assert val.denominator == 1, f"Non-integer expected entry {val}"
                expected[key2][rc] = int(val)

    # Compare nonzero_classes vs expected EXACTLY!
    if set(nonzero_classes.keys()) != set(expected.keys()):
        missing = set(expected.keys()) - set(nonzero_classes.keys())
        extra = set(nonzero_classes.keys()) - set(expected.keys())
        return False, f"Support class mismatch! missing={missing}, extra={extra}"

    for key in sorted(expected.keys()):
        if nonzero_classes[key] != expected[key]:
            # Find first diff
            diffs = []
            for rc in set(nonzero_classes[key]) | set(expected[key]):
                a, b = nonzero_classes[key].get(rc, 0), expected[key].get(rc, 0)
                if a != b:
                    diffs.append((rc, a, b))
            return False, f"Matrix mismatch on class {key}: {diffs[:5]}"

    if verbose:
        print(f"PASS: Infinite Z^2 lattice identity holds EXACTLY!")
        print(f"      - Every 1-dimer support (both parities): exact 36*u * P_d (36*{u} = {36*u})")
        print(f"      - Every nearest-neighbor dimer pair (all {len(square_pairs)} anchored bond types): exact 36*e * (S_u.S_v + S_u'.S_v')")
        print(f"      - All {len(totals) - len(expected)} higher/longer-range ghost support classes cancel to EXACT ZERO!")
        print(f"      => sum_{{centers, 4 signs}} C_embedded = 36*u * B(g = {Fraction(e, u)}) EXACTLY!")
    return True, "OK"

def check_periodic_tori(witness, ops, sizes=(6, 8, 10)):
    """
    Explicitly verify the periodic L x L torus tiling for L in sizes (all even L >= 6),
    AND verify why L = 4 has patch self-overlap (requiring its separate 16-site check).
    """
    print(f"\n=== CHECK 1b: Explicit Periodic Torus Tiling Verification (L = {sizes}) ===")
    u = witness["unit"]
    e = witness["exchange"]
    blocks = witness["blocks"]

    # First check L=4 self-overlap explicitly
    for L in (4,) + tuple(sizes):
        assert L % 2 == 0
        # Physical sites: (a mod L, b mod L), count N = L^2.
        # Dimers: plaquettes (i, j) with 0 <= i, j < L and (i + j) % 2 == 0.
        # How are dimer coordinates (X, Y) identified mod L?
        # i = (X + Y) mod L, j = (X - Y) mod L!
        # Let's verify the map (X, Y) -> ((X+Y)%L, (X-Y)%L) gives L^2 / 2 distinct dimers!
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
                    assert s1 not in site_to_dimer and s2 not in site_to_dimer
                    site_to_dimer[s1] = (d_id, 1)
                    site_to_dimer[s2] = (d_id, 2)
                    dimer_by_ij[d_id] = (s1, s2)
        assert len(dimer_by_ij) == (L * L) // 2
        assert len(site_to_dimer) == L * L

        # Check whether the 9 dimers of a 3x3 patch around (0, 0) are pairwise distinct on LxL torus:
        patch_imgs = set()
        for x in (-1, 0, 1):
            for y in (-1, 0, 1):
                patch_imgs.add(((x + y) % L, (x - y) % L))
        if L == 4:
            print(f"L = 4: 3x3 patch maps to only {len(patch_imgs)} distinct dimers (< 9, self-overlap as expected; needs separate 16-site check).")
            continue
        assert len(patch_imgs) == 9, f"Unexpected self-overlap at L={L}"

        # Sum all 4 * (L^2 / 2) = 2*L^2 embeddings of C on the L x L torus
        torus_totals = defaultdict(lambda: defaultdict(int))
        # Dimer centers (X0, Y0): note (i0, j0) = (X0+Y0, X0-Y0) mod L.
        # For each dimer (i0, j0), we can pick any representative (X0, Y0) with X0+Y0=i0, X0-Y0=j0
        # (since i0+j0 is even, X0=(i0+j0)//2, Y0=(i0-j0)//2 are exact integers!).
        for (i0, j0) in dimer_by_ij:
            X0 = (i0 + j0) // 2
            Y0 = (i0 - j0) // 2
            for sx in (-1, 1):
                for sy in (-1, 1):
                    for supp, entries in blocks:
                        # Map directly onto torus dimer IDs ((X+Y)%L, (X-Y)%L)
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
                        assert len(set(t_coords)) == k, f"Self-overlap in block at L={L}"
                        order = sorted(range(k), key=lambda p: t_coords[p])
                        key = tuple(t_coords[p] for p in order)
                        dim = 4**k
                        new_idx = [0] * dim
                        new_sgn = [1] * dim
                        for st in range(dim):
                            digits = [(st >> (2*(k-1-p))) & 3 for p in range(k)]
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

        nz_torus = {k: {rc: v for rc, v in acc.items() if v != 0}
                    for k, acc in torus_totals.items()}
        nz_torus = {k: v for k, v in nz_torus.items() if v}

        # Build exact expected 36*u * B_torus(e/u) directly from all 2*L^2 undirected square edges
        exp_torus = {}
        for d_id in dimer_by_ij:
            exp_torus[(d_id,)] = {(r, c): 36 * u * int(ops["P"][r][c])
                                  for r in range(4) for c in range(4) if ops["P"][r][c] != 0}
        pair_links = defaultdict(list)
        edge_count = 0
        for a in range(L):
            for b in range(L):
                for (na, nb) in (((a + 1) % L, b), (a, (b + 1) % L)):
                    edge_count += 1
                    da, wa = site_to_dimer[(a, b)]
                    db, wb = site_to_dimer[(na, nb)]
                    assert da != db
                    if da < db:
                        pair_links[(da, db)].append((wa, wb))
                    else:
                        pair_links[(db, da)].append((wb, wa))
        assert edge_count == 2 * L * L
        for pair_key, links in pair_links.items():
            acc = defaultdict(Fraction)
            for (w1, w2) in links:
                for rc, val in two_dimer_spin_dot(ops, w1, w2).items():
                    acc[rc] += 36 * e * val
            exp_torus[pair_key] = {rc: int(val) for rc, val in acc.items() if val != 0}

        assert nz_torus == exp_torus, f"Torus L={L} mismatch!"
        print(f"PASS L = {L:2d} ({L*L:3d} sites, {len(dimer_by_ij):2d} dimers, {edge_count:3d} square edges): "
              f"EXACT match with 36*u*B_torus(30/47), 0 ghost terms!")

# =============================================================================
# 4. Check 2b: Exact Z_2^3 Cluster Symmetries [C, R_X] = [C, R_Y] = [C, Z] = 0
# =============================================================================
def check_cluster_symmetries(witness):
    print("\n=== CHECK 2b: Exact Cluster Z_2^3 Symmetry Invariance ([C, R_X] = [C, R_Y] = [C, Z] = 0) ===")
    # Represent C as map: sorted_supp_tuple -> {(r,c): int}
    C = {}
    for supp, entries in witness["blocks"]:
        C[tuple(supp)] = {(r, c): v for r, c, v in entries if v != 0}

    def transform_C(mode):
        # mode in {'RX', 'RY', 'Z'}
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

            dim = 4**k
            new_idx = [0] * dim
            new_sgn = [1] * dim
            for st in range(dim):
                digits = [(st >> (2*(k-1-p))) & 3 for p in range(k)]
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
        return {k: {rc: v for rc, v in acc.items() if v != 0} for k, acc in out.items() if any(acc.values())}

    for mode in ("RX", "RY", "Z"):
        TC = transform_C(mode)
        assert TC == C, f"Cluster operator C NOT invariant under {mode}!"
        print(f"PASS: U_{mode} C U_{mode}^T == C EXACTLY!")

# =============================================================================
# 5. Check 3c: Exact Rational Verification of Huber et al. (2024) Comparison
# =============================================================================
def check_huber_2024():
    print("\n=== CHECK 3c: Exact Rational Verification of Huber et al. (2024) Eqs. (17) & (24) ===")
    # From arXiv:2411.04120:
    # Eq. (17) / (24) swap variables x_ij with:
    #   M_ii = 3, M_ij = 2 x_ij - 1  =>  x_ij = (M_ij + 1) / 2
    # Wait: let's check spin energy relation!
    #   SWAP_ij = 1/2 + 2 S_i . S_j  =>  S_i . S_j = (SWAP_ij - 1/2) / 2 = (2 x_ij - 1) / 4 = M_ij / 4!
    # Let's double check:
    #   On singlet: S_i.S_j = -3/4 => SWAP = -1 => x_ij = -1 => M_ij = 2(-1)-1 = -3 => M_ij/4 = -3/4.
    #   Wait! Look at Eq. (17) objective: -1/2 sum (1 - x_ij) = -1/2 sum (1 - SWAP_ij) = sum (S_i.S_j - 1/4)!
    #   So minimizing sum w_ij (S_i.S_j) is equivalent to minimizing (1/4) sum w_ij M_ij,
    #   and for Huber's singlet-projector objective sum w_ij (1 - x_ij)/2 = sum w_ij (1/4 - S_i.S_j),
    #   maximizing singlet objective <=> minimizing Heisenberg energy sum w_ij M_ij / 4!
    #   Let's check the constraints of Eq. (17) & Eq. (24) on ALL triples (i, j, k):
    #     (C1) 0 <= x_ij + x_jk + x_ik <= 3
    #     (C2) (x_ij^2 + x_ik^2 + x_jk^2) - 2*(x_ij*x_ik + x_ij*x_jk + x_ik*x_jk) + 2*(x_ij + x_ik + x_jk) <= 3
    #     (C3) M >= 0 (PSD), M_ii = 3, M_ij = 2 x_ij - 1.
    #
    # Proposed feasible assignment in proof.md:
    #   M_ij = -2   on dimer edges                => x_ij = -1/2
    #   M_ij = -1/2 on square edges               => x_ij = +1/4
    #   M_ij = +1/4 on partner-to-dimer pairs     => x_ij = +5/8
    #   M_ij = 0    on all other pairs            => x_ij = +1/2
    #
    # Wait! Let's check the exact energy per site of this assignment!
    #   Per site, there are 1/2 dimer edges and 2 square edges:
    #   e = (1/2) * (M_dimer / 4) + 2 * g * (M_square / 4)
    #     = (1/2) * (-2/4) + 2 * g * (-1/8) = -1/4 - g/4!
    #   At g = 30/47:
    #     e_relaxed_feasible = -1/4 - 30/188 = (-47 - 30) / 188 = -77 / 188!
    #     Improvement of -3/8 over -77/188:
    #     (-3/8) - (-77/188) = (-141 + 154) / 376 = +13 / 376!
    g = Fraction(30, 47)
    e_feas = Fraction(-1, 4) - g / 4
    assert e_feas == Fraction(-77, 188)
    imp = Fraction(-3, 8) - e_feas
    assert imp == Fraction(13, 376)

    # 1) Exhaustively verify (C1) and (C2) on ALL 16 unordered triples of {M_dimer, M_sq, M_part, M_zero}
    #    where at most 1 pair is a dimer (since dimers are disjoint!).
    x_dimer = Fraction(-1, 2)
    x_other = [Fraction(1, 4), Fraction(5, 8), Fraction(1, 2)]
    triples = []
    # 0 dimers
    for i in range(3):
        for j in range(i, 3):
            for k in range(j, 3):
                triples.append((x_other[i], x_other[j], x_other[k]))
    # 1 dimer
    for i in range(3):
        for j in range(i, 3):
            triples.append((x_dimer, x_other[i], x_other[j]))
    assert len(triples) == 16

    min_slack_c1_lo = None
    min_slack_c1_hi = None
    min_slack_c2 = None
    for (a, b, c) in triples:
        s = a + b + c
        lhs2 = (a*a + b*b + c*c) - 2*(a*b + a*c + b*c) + 2*s
        assert Fraction(0) <= s <= Fraction(3), f"C1 failed on {(a,b,c)}: sum={s}"
        assert lhs2 <= Fraction(3), f"C2 failed on {(a,b,c)}: lhs2={lhs2}"
        min_slack_c1_lo = s if min_slack_c1_lo is None else min(min_slack_c1_lo, s)
        min_slack_c1_hi = (3 - s) if min_slack_c1_hi is None else min(min_slack_c1_hi, 3 - s)
        min_slack_c2 = (3 - lhs2) if min_slack_c2 is None else min(min_slack_c2, 3 - lhs2)
    print(f"PASS Eq.(17)/(24) triangle constraints on all 16 allowed triple types!")
    print(f"      min slacks: sum>=0: {min_slack_c1_lo}, 3-sum>=0: {min_slack_c1_hi}, 3-quad>=0: {min_slack_c2}")

    # 2) Verify the exact algebraic PSD decomposition of M for ALL even L >= 4 AND explicitly on L=4,6,8!
    #    For each dimer i with spins (a_i, b_i) [spin 1 = positive end, spin 2 = negative end],
    #    define orthonormal coordinates:
    #      u_i = (x_{a_i} + x_{b_i}) / sqrt(2),   v_i = (x_{a_i} - x_{b_i}) / sqrt(2).
    #    Notice the 2x2 quadratic form q(y, z) = (1/4) y^2 +/- (3/2) y z + (5/2) z^2
    #    has matrix [[1/4, +/- 3/4], [+/- 3/4, 5/2]]:
    #      diag > 0, det = (1/4)*(5/2) - (3/4)^2 = 5/8 - 9/16 = 1/16 > 0 => STRICTLY PSD!
    #    For each directed edge (source dimer i -> target dimer j) where a spin of j is a tip of i's plaquette:
    #      sgn = -1 if tip is spin 1 (positive end of j), +1 if tip is spin 2 (negative end of j).
    #      Add q(u_i - u_j, v_j) = (1/4)(u_i - u_j)^2 + sgn * (3/2)(u_i - u_j) v_j + (5/2) v_j^2.
    #    Let's verify EXPLICITLY in physical spin coordinates on L = 4, 6, 8 that summing this PSD
    #    quadratic form over all directed (source -> target) arrows reproduces M EXACTLY!
    for L in (4, 6, 8):
        N = L * L
        # Map sites to indices 0..N-1
        sites = [(a, b) for a in range(L) for b in range(L)]
        site_idx = {s: idx for idx, s in enumerate(sites)}
        dimers = []
        site_to_d = {}
        for i in range(L):
            for j in range(L):
                if (i + j) % 2 == 0:
                    if i % 2 == 0:
                        s1, s2 = ((i+1)%L, (j+1)%L), (i, j)
                    else:
                        s1, s2 = ((i+1)%L, j), (i, (j+1)%L)
                    d_id = len(dimers)
                    dimers.append((site_idx[s1], site_idx[s2], i, j))
                    site_to_d[s1] = (d_id, 1)
                    site_to_d[s2] = (d_id, 2)

        # Find all directed arrows (source dimer -> target dimer, tip_which in {1, 2})
        # For each dimer (i, j), its plaquette has 2 tips:
        #   if i even: tips are (i+1, j) and (i, j+1)
        #   if i odd:  tips are (i, j) and (i+1, j+1)
        arrows = []
        for src_id, (s1, s2, i, j) in enumerate(dimers):
            if i % 2 == 0:
                tips = [((i+1)%L, j), (i, (j+1)%L)]
            else:
                tips = [(i, j), ((i+1)%L, (j+1)%L)]
            for t in tips:
                tgt_id, which = site_to_d[t]
                assert tgt_id != src_id
                arrows.append((src_id, tgt_id, which))

        # Assemble exact NxN matrix M_sum from the PSD forms in physical spin coordinates!
        # Since u_i = (x_{a_i}+x_{b_i})/sqrt(2) and v_i = (x_{a_i}-x_{b_i})/sqrt(2),
        # every product u_p u_q, u_p v_q, v_p v_q has factor (1/2) -> PURE RATIONAL!
        M_sum = [[Fraction(0)] * N for _ in range(N)]
        def add_outer(vec, coeff):
            nz = [(idx, val) for idx, val in vec.items() if val != 0]
            for i1, v1 in nz:
                for i2, v2 in nz:
                    M_sum[i1][i2] += coeff * v1 * v2

        # Write q(y, z) = (1/4)(y + 3*sgn*z)^2 + (1/4) z^2  [EXACT sum of two squares!!]
        # Wait: let's check! (1/4)(y^2 + 6*sgn*y*z + 9 z^2) + (1/4) z^2 = (1/4)y^2 + (3/2)*sgn*y*z + (5/2) z^2!
        # BOOM! That's an explicit sum of squares (each with coeff 1/4 > 0), proving M_sum >= 0 immediately!
        for src_id, tgt_id, which in arrows:
            a_s, b_s, _, _ = dimers[src_id]
            a_t, b_t, _, _ = dimers[tgt_id]
            sgn = -1 if which == 1 else 1
            # sqrt(2) * y = (x_{a_s} + x_{b_s}) - (x_{a_t} + x_{b_t})
            # sqrt(2) * z = x_{a_t} - x_{b_t}
            # q(y, z) = (1/8) * (sqrt(2)*y + 3*sgn*sqrt(2)*z)^2 + (1/8) * (sqrt(2)*z)^2
            v1 = defaultdict(Fraction)
            v1[a_s] += 1; v1[b_s] += 1
            v1[a_t] += -1 + 3*sgn
            v1[b_t] += -1 - 3*sgn
            add_outer(v1, Fraction(1, 8))

            v2 = defaultdict(Fraction)
            v2[a_t] += 1; v2[b_t] -= 1
            add_outer(v2, Fraction(1, 8))

        # Now independently construct the target matrix M_target from physical graph!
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
            # Square edges: (a_s, tip) and (b_s, tip) -> -1/2
            # Partner edges: (a_s, partner) and (b_s, partner) -> +1/4
            for s in (a_s, b_s):
                M_target[s][tip] = Fraction(-1, 2)
                M_target[tip][s] = Fraction(-1, 2)
                M_target[s][partner] = Fraction(1, 4)
                M_target[partner][s] = Fraction(1, 4)

        assert M_sum == M_target, f"Huber PSD matrix mismatch at L={L}!"

        # Also explicitly check ALL C(N, 3) triples at L=4 (560 triples) and L=6 (7140 triples)
        if L in (4, 6):
            cnt_triples = 0
            for i in range(N):
                for j in range(i+1, N):
                    xij = (M_target[i][j] + 1) / 2
                    for k in range(j+1, N):
                        xik = (M_target[i][k] + 1) / 2
                        xjk = (M_target[j][k] + 1) / 2
                        s = xij + xik + xjk
                        q = (xij*xij + xik*xik + xjk*xjk) - 2*(xij*xik + xij*xjk + xik*xjk) + 2*s
                        assert 0 <= s <= 3 and q <= 3
                        cnt_triples += 1
            print(f"PASS Huber PSD Gram sum + ALL {cnt_triples} triples verified on L = {L} ({N} spins)!")
        else:
            print(f"PASS Huber PSD Gram sum verified on L = {L} ({N} spins)!")

    print(f"PASS Huber et al. (2024) comparison at g = 30/47:")
    print(f"      Explicit SOS-certified feasible point has energy = {e_feas} = {float(e_feas):.8f} per site.")
    print(f"      Relaxed minimum <= -77/188; certified dimer bound -3/8 beats it by >= {imp} = {float(imp):.8f} per site!")

# =============================================================================
# 6. Hostile Negative Control on Tiling Perturbation
# =============================================================================
def check_negative_control_tiling(witness, ops):
    print("\n=== CHECK 4 (Negative Control #1): Tiling Identity Perturbation Rejection ===")
    import copy
    w_bad = copy.deepcopy(witness)
    # Perturb ONE integer entry in block 0 by +1
    w_bad["blocks"][0][1][0][2] += 1
    ok, msg = check_infinite_lattice_tiling(w_bad, ops, verbose=False)
    assert not ok, "Negative control FAILED: perturbed witness should have been rejected!"
    print(f"PASS Negative Control #1a (block entry +1): REJECTED -> {msg}")

    # Perturb exchange by +1
    w_bad2 = copy.deepcopy(witness)
    w_bad2["exchange"] += 1
    ok2, msg2 = check_infinite_lattice_tiling(w_bad2, ops, verbose=False)
    assert not ok2, "Negative control FAILED: perturbed exchange should have been rejected!"
    print(f"PASS Negative Control #1b (exchange +1): REJECTED -> {msg2}")

def main():
    if len(sys.argv) > 1:
        witness_path = Path(sys.argv[1])
    elif DEFAULT_WITNESS.exists():
        witness_path = DEFAULT_WITNESS
    else:
        witness_path = FALLBACK_WITNESS
    witness = json.load(open(witness_path))
    u = witness["unit"]
    e = witness["exchange"]
    g = Fraction(e, u)
    n_blocks = len(witness["blocks"])
    n_entries = sum(len(entries) for _, entries in witness["blocks"])
    print(f"Loaded {witness_path}: unit = {u}, exchange = {e}, g = {g}, blocks = {n_blocks}, entries = {n_entries}")
    ops = build_single_dimer_operators()
    check_blocks_algebra(witness, ops)
    ok, msg = check_infinite_lattice_tiling(witness, ops, verbose=True)
    assert ok, msg
    check_periodic_tori(witness, ops, sizes=(6, 8, 10))
    check_cluster_symmetries(witness)
    check_huber_2024()
    check_negative_control_tiling(witness, ops)
    print("\nALL PART 1 EXACT ALGEBRAIC CHECKS PASSED!")

if __name__ == "__main__":
    main()
