# Exact Thermodynamic-Limit Dimer-Phase Bound `g_d >= 30/47` for the 2D Spin-1/2 Shastry-Sutherland Model

## Summary of Certified Results

For the 2D spin-1/2 Shastry-Sutherland Heisenberg antiferromagnet (`SrCu_2(BO_3)_2` model) with unit intradimer exchange `J_D = 1` and interdimer square-lattice exchange `g = J / J_D`, we prove with an exact integer dual certificate and standalone exact-arithmetic verification suite that:

1. **Exact Ground State and Energy Density (`g_d >= 30/47`):** The dimer-singlet product state `|D>` is the unique ground state with exact ground-state energy density
   ```text
   e_0(g) = -3/8 = -0.375 per site
   ```
   throughout `0 <= g <= 30/47` (`0.6382978723404255...`) on every even periodic `L x L` torus (`L >= 4`) and in the thermodynamic limit, certifying **`g_d >= 30/47`**.
2. **Improvement over Prior Certified Bounds:**
   - Improves Low and Muller-Hartmann (2001, `cond-mat/0104385`, `0.5914`) by **`+0.0469`**, closing **`~56%`** of the gap to the numerical transition `g_c ~ 0.675`.
   - Strictly improves OpenRSI-Physics D20 (Nov 25, 2026, `63/100 = 0.6300`, `L >= 6`) by exact **`39/4700`** (`~+0.00830`, closing **`~18.4%`** of the remaining gap to `0.675`) and additionally certifies the 16-site `4 x 4` periodic torus (`L = 4`).
3. **Uniform Finite-Volume Spectral Gap Corollary:** By exact affine interpolation between `g = 0` and `g = 30/47`, the spectral gap `Delta_L(g)` satisfies
   ```text
   Delta_L(63/100) >= 13/1000 = 0.013
   ```
   uniformly for all even periodic `L >= 4`.
4. **Strict Energy Lower-Bound Improvement vs. Huber et al. (2024):** At `g = 30/47`, we exhibit an exact rational sum-of-squares feasible point for the swap-operator SDP relaxation of Huber et al. (2024, `arXiv:2411.04120`, Eqs. (17) and (24)) with energy `-1/4 - g/4 = -77/188` (`~-0.40957447`) per site on every even `L >= 4`. Our certified exact energy `-3/8` strictly improves on their relaxed minimum at `g = 30/47` by **`>= 13/376`** (`~0.03457447`) per site.

## Literature Context

| Benchmark | Bound / Estimate | Scope |
|---|---|---|
| Shastry and Sutherland (1981) | `g_d >= 1/2` (`0.5000`) | Exact analytical triangle bound |
| Low and Muller-Hartmann (2001), `cond-mat/0104385` | `0.5914 <= g_d <= 0.7050` | 31-spin cluster lower bound; variational upper bound |
| OpenRSI-Physics D20 (Nov 25, 2026) | `g_d >= 63/100` (`0.6300`) | 18-site cluster certificate, even periodic `L >= 6` |
| **This work (Dec 29, 2026)** | **`g_d >= 30/47` (`~0.63829787`)** | **Exact integer 18-site certificate (`L >= 6`, bulk) + direct 16-site `4 x 4` torus (`L = 4`)** |
| Corboz and Mila (2013); Lee et al. (2019) | `g_c ~ 0.675` | Numerical iPEPS / DMRG dimer-to-plaquette transition |
| McBee (Dec 25, 2026), Zenodo `10.5281/zenodo.25643697` | `g_d <= 697/1000` (`0.6970`) | Certified variational upper bound |

Combined with the Dec 25, 2026 certified upper bound `697/1000`, the exact dimer-phase boundary is now bracketed rigorously by `30/47 <= g_d <= 697/1000` (`0.63829787 <= g_d <= 0.6970`).

## Exact Verification Record

All claims are certified by three standalone exact-arithmetic verifiers in `verification/` against `witnesses/witness.json` (SHA-256 `184483bf811bec0b20402a094bbc8bdcbbf65acbec99c0332c59020d4dbd9469`):

1. **Exact Tiling, `SU(2)` Invariance, and Huber Comparison (`verification/audit_1_tiling_su2_huber.py`):**
   - `unit = 987,000,000`, `exchange = 630,000,000` (`g = 30/47`), `59` symmetric integer blocks, `12,109` entries.
   - All 59 blocks kill the local singlet state `|D_9>` and satisfy exact `[B_k, S_tot^z] = [B_k, sqrt(2) S_tot^+] = [B_k, sqrt(2) S_tot^-] = 0`.
   - Exact infinite-lattice `Z^2` tiling reproduces `36 u B(30/47)` across all 6 Hamiltonian support classes, with all 24 ghost classes canceling to exact zero; explicit torus descent verified on `L = 6, 8, 10`.
   - Exact cluster `Z_2^3` invariance (`R_X`, `R_Y`, `Z`) verified.
   - Huber et al. (2024) Eqs. (17) and (24) feasible point verified over all 16 triple types and explicitly as a rational sum-of-squares Gram matrix on `L = 4, 6, 8` (plus all `560` triples at `L = 4` and `7,140` triples at `L = 6`), proving `>= 13/376` improvement at `g = 30/47`.
   - Negative controls #1a (block entry `+1`) and #1b (`exchange +1`) rejected.

2. **Exact 128-Bit Positivity on All `48,619` Nonvacuum `S_z = 0` Directions (`verification/audit_2_positivity.cpp`):**
   - Decomposes the `48,620`-dimensional `S_z = 0` space into 8 exact orthogonal `Z_2^3` sectors (`6194, 6066, 6031, 6159, 5996, 6123 (+1 vac), 6089, 5961`), confirming exact `8 C F_s = F_s (8 D_s^{-1}) A_s` invariance.
   - Certifies `2^48 A_s - L L^T` strictly diagonally dominant in exact `__int128` across all 8 sectors (`48,619` nonvacuum directions), with global worst exact Gershgorin margin `61,469,174,667,044,623,655` (sector `--+`, `n = 6089`), proving `lambda_min(A_s) >= 218,382.38 > 0`.
   - Negative controls #2 (`g = 0.70`), #3 (`g = 0.645`), #4 (`g = 0.6384`), and #5 (diagonal entry corruption) all rejected with exact `__int128` refutation witnesses.

3. **Direct Exact 16-Site `4 x 4` Periodic Torus Certification (`verification/audit_3_torus16.cpp`):**
   - Verifies `188 B_{4x4}(30/47) |D_16> = 0` directly from the 8 dimers and 32 square edges on 16 spins (`E_0 = -6`, `e_0 = -3/8`).
   - Certifies all `12,870` `S_z = 0` directions across all 8 `<T_{2,0}, T_{0,2}, Z>` sectors strictly positive definite in exact `__int128` at `S = 2^26` (1D vacuum lifted in sector 0), with minimum exact margin `565,832,269,695,749,466`.
   - Negative control #6 (`g = 0.70`) rejected with exact `v^T A v = -79,535,409,196,544 < 0`.

![Certified dimer-phase energy density and exact 128-bit sector margins](../figures/diagnostic.png)
