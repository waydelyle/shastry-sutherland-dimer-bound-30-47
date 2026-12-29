# Exact Certificate and Proof of `g_d >= 30/47`

## 1. Model Definition and Normalization

Consider the 2D spin-1/2 Shastry-Sutherland Heisenberg antiferromagnet (`SrCu_2(BO_3)_2` model) on an even periodic `L x L` square lattice (`L >= 4`, `N = L^2` sites), with each spin component normalized as half a Pauli matrix (`S_i = sigma_i / 2`). Let `E_sq` denote all `2N` undirected nearest-neighbor square-lattice edges, and let `D` denote the `N/2` disjoint orthogonal diagonal dimers: for every plaquette lower-left corner `(i, j)` with `i + j` even, take the diagonal `(i, j) -- (i+1, j+1)` when `i` is even, and `(i, j+1) -- (i+1, j)` when `i` is odd (all coordinates modulo `L`).

With unit intradimer exchange `J_D = 1` and interdimer square exchange `g = J / J_D >= 0`, define

```text
H_L(g) = sum_{d in D} S_{i(d)} . S_{j(d)}  +  g sum_{(u,v) in E_sq} S_u . S_v,
P_d    = S_{i(d)} . S_{j(d)} + 3/4  (orthogonal projector onto the triplet subspace of dimer d),
B_L(g) = H_L(g) + (3/8) N  =  sum_{d in D} P_d  +  g sum_{(u,v) in E_sq} S_u . S_v.
```

Let `|D>` be the product state of spin singlets `(|ud> - |du>) / sqrt(2)` on every dimer `d in D`. Because each decorated plaquette connects a dimer `d` symmetrically to each of its two square-lattice tip spins `t` via `(S_{i(d)} + S_{j(d)}) . S_t = T_d . S_t`, and the total dimer spin `T_d` annihilates the dimer singlet, `|D>` is an exact eigenstate of `B_L(g)` with eigenvalue `0` (corresponding to `H_L(g) |D> = -(3/8) N |D>`, energy density `-3/8` per site) for all `g`. No symmetry assumption on competing ground states is required.

## 2. Dual Sum-of-Local-Operators Strategy

To certify `B_L(g*) >= 0` uniformly for all even `L >= 6` and in the thermodynamic limit, it suffices to exhibit a finite-range Hermitian operator `C` supported on a 9-dimer (18-spin) cluster such that:

1. **Exact Global Tiling Identity:** Averaging `C` over all lattice translations and point-group embeddings reproduces a positive integer multiple of `B_L(g*)` exactly, with all non-Hamiltonian ("ghost") interactions canceling identically to zero.
2. **Exact Local Positivity and Singlet Kernel:** `C |D_9> = 0`, `C` is strictly `SU(2)` spin-rotation invariant, and `C` is strictly positive definite on the orthogonal complement of `|D_9>` on the 9-dimer Hilbert space.

Because `C` is a finite-range operator with exact integer entries in the singlet-triplet basis, positivity and the tiling identity can be verified completely independently of the numerical search that produced `C`.

## 3. Local Operator Encoding and Global Tiling Identity

The certificate file `witnesses/witness.json` stores exact integers `u = unit = 987,000,000`, `e = exchange = 630,000,000` (giving `g* = e / u = 30/47`), and 59 sparse symmetric integer blocks totaling `12,109` entries.

Order the 9 dimers of the `3 x 3` cluster lexicographically by `(x, y) in {-1, 0, 1}^2`, with physical plaquette centers at

```text
(1/2, 1/2) + x (1, 1) + y (1, -1).
```

Call the `(1, 1)` axis `X` and the `(1, -1)` axis `Y`. A dimer lies along `X` when `x + y` is even and along `Y` when `x + y` is odd; its first spin is placed at the positive end along its axis. On each dimer, order the local orthonormal singlet-triplet basis as

```text
0: |s>  = (|ud> - |du>) / sqrt(2)   (S = 0, m = 0)
1: |t-> = |dd>                      (S = 1, m = -1)
2: |t0> = (|ud> + |du>) / sqrt(2)   (S = 1, m = 0)
3: |t+> = |uu>                      (S = 1, m = +1)
```

using lexicographic tensor order (first dimer index most significant). Swapping the two spins of a dimer acts as `diag(-1, +1, +1, +1)` in this basis, so reversing an axis contributes a minus sign solely on the singlets aligned with that axis. Write `C` for the sum of the 59 stored blocks (each acting as the identity outside its listed support of 1, 2, or 3 dimers).

Embed the `3 x 3` patch centered at every dimer `(X_0, Y_0)` of the infinite dimer lattice `Z^2`. When `X_0 + Y_0` is odd (center dimer along `Y`), first swap the patch axes `(x, y) -> (y, x)`. At every center, sum over all four sign reflections `(s_x, s_y) in {-1, +1}^2` of the output axes. Grouping terms by canonical sorted physical support (30 distinct translation-equivalence classes up to anchor parity), exact integer summation in `verification/audit_1_tiling_su2_huber.py` establishes:

- On every 1-dimer support (both parities): exact `36 u P_d = 35,532,000,000 P_d`.
- On every nearest-neighbor dimer pair (all 4 anchored bond types): exact `36 e (S_u . S_v + S_{u'} . S_{v'})`.
- On all 24 remaining longer-range or 3-dimer support classes: exact zero matrix.

Hence, as an exact operator identity on `Z^2`,

```text
sum_{centers, (s_x, s_y) in {-1,+1}^2} C_embedded = 36 u B(30/47).
```

For every even periodic `L x L` torus with `L >= 6`, all 9 dimers of a single `3 x 3` patch map to pairwise distinct dimers modulo `L` (physical center differences are at most 4 in each coordinate, whereas torus wrap requires distance `>= L >= 6`). Therefore, the infinite-lattice operator identity descends verbatim to every even `L >= 6` periodic torus. `verification/audit_1_tiling_su2_huber.py` additionally checks torus incidence and exact equality explicitly at `L = 6, 8, 10`, and confirms that `L = 4` has patch self-overlap (7 distinct dimers instead of 9), which is why `L = 4` is certified directly in Section 5.

## 4. Exact `SU(2)` Reduction and 128-Bit Integer Positivity Certification

In `verification/audit_1_tiling_su2_huber.py`, every one of the 59 integer blocks `B_k` is verified in exact integer arithmetic to satisfy:
1. Real symmetry: `B_k = B_k^T`.
2. Singlet kernel: row 0 and column 0 vanish identically, so `B_k |D_9> = 0`.
3. Strict `SU(2)` spin-rotation invariance: `[B_k, S_tot^z] = [B_k, sqrt(2) S_tot^+] = [B_k, sqrt(2) S_tot^-] = 0`.

Because 9 dimers comprise 18 spin-1/2 particles, every irreducible `SU(2)` multiplet has integer total spin `S in {0, 1, ..., 9}` and therefore contains a weight-zero (`S_tot^z = 0`) state. By `SU(2)` invariance, `C` is positive semidefinite with unique 1-dimensional kernel `span{|D_9>}` on the full `4^9 = 262,144`-dimensional Hilbert space if and only if `C` is strictly positive definite on the `binom(18, 9) - 1 = 48,619`-dimensional nonvacuum `S_tot^z = 0` subspace.

The three operators `R_X` (reflection along `X`), `R_Y` (reflection along `Y`), and `Z` (global spin flip `sigma_x^{otimes 18}`) are exact commuting signed permutation involutions (`Z_2^3`) that commute with `C` (verified both algebraically on blocks in `audit_1` and on all `48,620` basis states in `audit_2`). Projecting each `Z_2^3` orbit onto the 8 characters `(c_x, c_y, c_z) in {-1, +1}^3` yields exact integer orthogonal sector bases `F_s` (entries in `{-1, 0, +1}`, no irrational normalization) partitioning the `48,619` nonvacuum directions into 8 blocks of dimensions

```text
6194, 6066, 6031, 6159, 5996, 6123 (+1 vacuum |D_9>), 6089, 5961
```

summing to `48,619` (`+1` vacuum `= 48,620`). Exact block-diagonal invariance `8 C F_s = F_s (8 D_s^{-1}) A_s`, where `A_s = F_s^T C F_s` and `D_s = F_s^T F_s`, is verified identically in integer arithmetic for every sector.

To prove strict positive definiteness `A_s > 0` with zero reliance on floating-point accuracy, `verification/audit_2_positivity.cpp` uses LAPACK `dpotrf_` solely as an untrusted oracle to propose an integer lower-triangular factor `L` scaled by `S = 2^24` (from `A_s - 0.5 lambda_min I`), and then computes the exact residual matrix

```text
R = S^2 A_s - L L^T = 2^48 A_s - L L^T
```

entirely in signed 128-bit integer arithmetic (`__int128`), after verifying `max_i ||L_i||_2^2 < 2^120` (guaranteeing zero `__int128` overflow by Cauchy-Schwarz). In all 8 sectors, every row satisfies the strict Gershgorin diagonal dominance inequality

```text
R_{ii} - sum_{j != i} |R_{ij}| >= m_s > 0,
```

which proves `R > 0` and hence `A_s = S^{-2} (L L^T + R) >= (m_s / 2^48) I > 0` rigorously.

## 5. Direct Exact Certification of the 16-Site (`4 x 4`) Periodic Torus

Because `3 x 3` patches self-overlap at `L = 4`, `verification/audit_3_torus16.cpp` constructs the exact scaled 16-spin physical Hamiltonian `M = 188 B_{4x4}(30/47)` directly from the 8 dimers and 32 square edges on the `4 x 4` periodic torus in the `binom(16, 8) = 12,870`-dimensional `S_tot^z = 0` basis (without using the 18-site cluster).

1. It verifies directly in exact integer arithmetic that the explicit 256-term dimer-singlet state `|D_16>` satisfies `M |D_16> = 0` (`E_0 = -6`, `e_0 = -3/8`).
2. Using the commuting `Z_2^3 = <T_{2,0}, T_{0,2}, Z>` symmetry group (two-site translations and global spin flip), it partitions the `12,870` states into 8 orthogonal integer sectors (`1731, 1539, 1568, 1632, 1568, 1632, 1568, 1632`), confirming `|D_16>` lies purely in sector 0 `(+1, +1, +1)`.
3. Adding `u_0 u_0^T` (where `u_0 = F_0^T |D_16>`) lifts solely the 1-dimensional vacuum direction `span{|D_16>}` without altering `|D_16>^\perp`.
4. Exact `__int128` Cholesky-Gershgorin certification at `S = 2^26` proves strict positive definiteness across all 8 sectors (`12,870` directions), establishing that `|D_16>` is the unique ground state of `H_{4x4}(30/47)` with exact energy `-6` (`-3/8` per site).

## 6. Thermodynamic Limit, Uniqueness, and Uniform Spectral Gap Corollary

Combining Sections 3-5 proves `B_L(30/47) >= 0` with unique ground state `|D>` (since any state annihilated by every embedded `C` must lie in the local singlet kernel on every patch, forcing `|D>`) for every even `L >= 4`. Since `B_L(0) = sum_{d in D} P_d >= 0` and `B_L(g)` is affine in `g`, convex interpolation yields for every `0 <= g <= g* = 30/47`:

```text
B_L(g) = (1 - g/g*) sum_{d in D} P_d  +  (g/g*) B_L(g*)  >=  (1 - g/g*) sum_{d in D} P_d.
```

This immediately establishes three consequences:
1. **Exact Ground-State Energy Density:** `e_0(g) = -3/8` per site on every even `L x L` torus (`L >= 4`) and in the thermodynamic limit `L -> infinity` (and likewise for open boundary squares via the standard `O(L)` boundary norm bound), proving `g_d >= 30/47`.
2. **Ground-State Uniqueness:** `|D>` is the unique ground state of `H_L(g)` on every even `L >= 4` periodic torus throughout `0 <= g <= 30/47`.
3. **Uniform Finite-Volume Spectral Gap:** Because `sum_{d in D} P_d` has unique eigenvalue `0` on `|D>` and spectral gap `1` on `|D>^\perp`, the spectral gap `Delta_L(g)` of `H_L(g)` satisfies `Delta_L(g) >= 1 - g/g*` uniformly for all even `L >= 4`. Evaluating at `g = 63/100` (the previous OpenRSI-Physics D20 certified endpoint) gives

```text
Delta_L(63/100) >= 1 - (63/100) / (30/47) = 1 - 2961/3000 = 39/3000 = 13/1000 = 0.013
```

uniformly for all even `L >= 4`.

## 7. Exact Comparison to Huber et al. (2024), Eqs. (17) and (24)

In Huber, Thompson, Parekh, and Gharibian (2024, `arXiv:2411.04120`, Eqs. (17) and (24)), the swap variables `x_{ij}` relate to the PSD Gram matrix `M` by `M_{ii} = 3` and `M_{ij} = 2 x_{ij} - 1`, so each Heisenberg term is `S_i . S_j = M_{ij} / 4`. On every even periodic `L x L` torus (`L >= 4`), define the symmetric matrix `M` by:

- `M_{ii} = 3` on the diagonal,
- `M_{ij} = -2` on dimer edges (`x_{ij} = -1/2`),
- `M_{ij} = -1/2` on square edges (`x_{ij} = +1/4`),
- `M_{ij} = +1/4` on the two remaining spin pairs between neighboring dimers (`x_{ij} = +5/8`),
- `M_{ij} = 0` on all other spin pairs (`x_{ij} = +1/2`).

Because dimers are disjoint, at most one edge in any triple `(i, j, k)` is a dimer, leaving 16 unordered triple types. Exact rational arithmetic in `verification/audit_1_tiling_su2_huber.py` verifies both linear and quadratic triangle constraints (`0 <= x_{ij} + x_{jk} + x_{ik} <= 3` and `x_{ij}^2 + x_{ik}^2 + x_{jk}^2 - 2(x_{ij} x_{ik} + x_{ij} x_{jk} + x_{ik} x_{jk}) + 2(x_{ij} + x_{ik} + x_{jk}) <= 3`) on all 16 triple types (and exhaustively on all `560` triples for `L = 4` and all `7,140` triples for `L = 6`).

To prove `M >= 0` analytically for all even `L >= 4`, introduce orthonormal dimer sum and difference coordinates `u_i = (x_{a_i} + x_{b_i}) / sqrt(2)` and `v_i = (x_{a_i} - x_{b_i}) / sqrt(2)`. For every directed arrow from source dimer `i` to target dimer `j` (where one spin of `j` is a tip of `i`'s plaquette, with `sgn = -1` if the tip is `a_j` and `+1` if `b_j`), sum the explicit sum-of-squares form

```text
q(u_i - u_j, v_j) = (1/4) (u_i - u_j + 3 sgn v_j)^2 + (1/4) v_j^2
                  = (1/4) (u_i - u_j)^2 + (3/2) sgn (u_i - u_j) v_j + (5/2) v_j^2.
```

Because each dimer has two outgoing and two incoming arrows with opposite incoming signs, the on-dimer cross terms cancel identically, yielding `diag(1, 5)` in `(u_i, v_i)` (i.e. `3` on spin diagonals and `-2` on dimers) and exact off-dimer entries `-1/2` at tips and `+1/4` at their partners. Thus `M` is an exact rational sum of squares (`M >= 0`) and is strictly feasible for Eqs. (17) and (24) at every even `L >= 4` (verified explicitly on `L = 4, 6, 8`).

The per-site energy of this feasible point is

```text
e_feas(g) = (1/2) (-2/4) + 2 g (-1/8) = -1/4 - g/4.
```

At `g = 30/47`, `e_feas(30/47) = -77/188 (~-0.40957447)`, so the relaxed minimum of Eqs. (17) and (24) is at most `-77/188`. Our certified exact energy `-3/8 = -0.375` therefore improves upon the Huber et al. (2024) relaxation minimum at `g = 30/47` by at least

```text
(-3/8) - (-77/188) = 13/376 (~0.03457447) per site.
```
