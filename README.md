# Exact Thermodynamic-Limit Dimer-Phase Bound `g_d >= 30/47` for the 2D Spin-1/2 Shastry-Sutherland Model

This repository contains the exact integer dual operator certificate and standalone exact-arithmetic verification suite proving that the dimer-singlet product state `|D>` is the unique ground state of the 2D spin-1/2 Shastry-Sutherland Heisenberg antiferromagnet (`SrCu_2(BO_3)_2` model) with exact ground-state energy density `e_0(g) = -3/8` per site throughout `0 <= g <= 30/47 (~0.63829787)` on every even periodic `L x L` torus (`L >= 4`) and in the thermodynamic limit.

## Certified Results

- **Exact thermodynamic-limit dimer-phase bound:** **`g_d >= 30/47`** (`0.6382978723404255...`), with unique ground state `|D>` and exact energy density `e_0(g) = -3/8` per site for all `0 <= g <= 30/47` on every even periodic `L x L` torus (`L >= 4`) and in the thermodynamic limit.
- **Improvement over Low and Muller-Hartmann (2001):** Exceeds `0.5914` (`cond-mat/0104385`) by **`+0.0469`**, closing **`~56%`** of the gap to the numerical transition `g_c ~ 0.675`.
- **Improvement over OpenRSI-Physics D20 (Nov 25, 2026):** Strictly exceeds `63/100 = 0.6300` (`L >= 6`) by exact **`39/4700`** (`~+0.00830`, closing **`~18.4%`** of the remaining gap to `0.675`) and additionally certifies the 16-site `4 x 4` periodic torus (`L = 4`).
- **Uniform finite-volume spectral gap corollary:** Exact convex interpolation gives **`Delta_L(63/100) >= 13/1000`** (`0.013`) uniformly for all even `L >= 4`.
- **Strict comparison vs. Huber et al. (2024):** At `g = 30/47`, `-3/8` strictly improves on the relaxed minimum (`<= -1/4 - g/4 = -77/188`) of Huber et al. (`arXiv:2411.04120`, Eqs. (17) and (24)) by **`>= 13/376`** (`~0.03457447`) per site on every even `L >= 4`.

## Context Table

| Reference | Bound / Value | Scope |
|---|---|---|
| Shastry and Sutherland (1981) | `g_d >= 1/2` (`0.5000`) | Exact analytical triangle decomposition |
| Low and Muller-Hartmann (2001), `cond-mat/0104385` | `0.5914 <= g_d <= 0.7050` | 31-spin cluster lower bound; variational upper bound |
| OpenRSI-Physics D20 (Nov 25, 2026) | `g_d >= 63/100` (`0.6300`) | 18-site cluster certificate (`L >= 6`) |
| **This work (Dec 29, 2026)** | **`g_d >= 30/47` (`~0.63829787`)** | **Exact 18-site integer certificate (`L >= 6`, bulk) + direct 16-site `4 x 4` torus (`L = 4`)** |
| Corboz and Mila (2013); Lee et al. (2019) | `g_c ~ 0.675` | Numerical iPEPS / DMRG dimer-to-plaquette transition |
| McBee (Dec 25, 2026), `10.5281/zenodo.25643697` | `g_d <= 697/1000` (`0.6970`) | Certified variational upper bound |

![Certified dimer-phase energy density and exact 128-bit sector margins](figures/diagnostic.png)

## Repository Layout

- `witnesses/witness.json` - Exact integer 18-site (9-dimer) cluster operator (`unit = 987,000,000`, `exchange = 630,000,000`, `g = 30/47`, 59 sparse symmetric blocks, `12,109` entries, SHA-256 `184483bf811bec0b20402a094bbc8bdcbbf65acbec99c0332c59020d4dbd9469`).
- `verification/audit_1_tiling_su2_huber.py` - Pure Python exact `int`/`Fraction` verifier (zero floats) for block symmetry, singlet kernel, strict `SU(2)` invariance, infinite `Z^2` and periodic `L = 6, 8, 10` tiling identities, `Z_2^3` invariance, Huber et al. (2024) Eqs. (17) and (24) comparison, and tiling negative controls.
- `verification/audit_2_positivity.cpp` - Standalone C++20 exact `__int128` Cholesky-Gershgorin positivity certifier over all 8 `Z_2^3` sectors (`48,619` nonvacuum `S_z = 0` directions + 1 vacuum) plus 4 exact negative controls (`g = 0.70`, `0.645`, `0.6384`, and diagonal corruption).
- `verification/audit_3_torus16.cpp` - Standalone C++20 exact `__int128` verifier for the 16-site `4 x 4` periodic torus (`12,870` `S_z = 0` states across 8 `<T_{2,0}, T_{0,2}, Z>` sectors) directly from physical spins, plus `g = 0.70` negative control.
- `paper/summary.md` - Concise scientific summary and verification record.
- `paper/proof.md` - Complete mathematical derivation and exact proof architecture.
- `paper/sources.md` - Literature conventions and benchmark comparison audit.
- `data/dead_end_ledger.csv` - Optimization search and intermediate calibration log distinguishing unverified numerical iterates from certified rational witnesses.
- `figures/diagnostic.png` and `figures/make_diagnostic.py` - Summary diagnostic figure and reproducible plotting script.
- `SHA256SUMS` - SHA-256 checksums for all tracked files.

## Quick Verification

All three verifiers run from the repository root with zero external Python packages required for `audit_1` and only a C++20 compiler with signed `__int128` and LAPACK (Accelerate on macOS or `-llapack -lblas` on Linux) for `audit_2` and `audit_3`. LAPACK is used strictly as an untrusted floating-point oracle; all positivity and refutation inequalities are proved in exact `__int128` integer arithmetic.

### 1. Verify Checksums

```sh
shasum -a 256 -c SHA256SUMS
```

### 2. Run Exact Tiling, `SU(2)`, and Huber Comparison Verifier (Python, zero floats)

```sh
python3 verification/audit_1_tiling_su2_huber.py
```

### 3. Compile and Run Exact `__int128` Positivity Verifiers (C++20)

On macOS:

```sh
clang++ -std=c++20 -O3 -Wall -Wextra verification/audit_2_positivity.cpp -framework Accelerate -o verification/audit_2_positivity
clang++ -std=c++20 -O3 -Wall -Wextra verification/audit_3_torus16.cpp -framework Accelerate -o verification/audit_3_torus16

./verification/audit_2_positivity
./verification/audit_3_torus16
```

On Linux (with `liblapack-dev` and `libblas-dev`):

```sh
g++ -std=c++20 -O3 -Wall -Wextra -pthread verification/audit_2_positivity.cpp -llapack -lblas -o verification/audit_2_positivity
g++ -std=c++20 -O3 -Wall -Wextra -pthread verification/audit_3_torus16.cpp -llapack -lblas -o verification/audit_3_torus16

./verification/audit_2_positivity
./verification/audit_3_torus16
```

### 4. Regenerate Figure (Optional)

```sh
python3 figures/make_diagnostic.py
```

## License

MIT License. See [LICENSE](LICENSE).
