# Literature Context and Benchmark Audit

This document summarizes the primary literature and public benchmark references for the dimer-singlet phase boundary `g_d` of the 2D spin-1/2 Shastry-Sutherland Heisenberg antiferromagnet (`SrCu_2(BO_3)_2` model), normalized with unit orthogonal dimer exchange `J_D = 1` and square-lattice exchange `g = J / J_D`.

## Certified and Numerical Benchmarks for `g_d`

| Reference | Bound / Value | Scope and Method | Comparison to This Work |
|---|---|---|---|
| Shastry and Sutherland (1981), *Physica B+C* 108, 1069 | `g_d >= 1/2` (`0.5000`) | Exact analytical triangle decomposition (`e_0(g) = -3/8` for `g <= 1/2`) | Baseline exact control |
| Low and Muller-Hartmann (2001), [cond-mat/0104385](https://arxiv.org/abs/cond-mat/0104385) | `0.5914 <= g_d <= 0.7050` | Lower bound from 31-spin cluster diagonalization; upper bound from variational plaquette state | This work improves the certified lower bound by `+0.0469` (closing `~56%` of the gap to `g_c ~ 0.675`) |
| Corboz and Mila (2013), *Phys. Rev. B* 87, 115144; Lee et al. (2019), *Phys. Rev. X* 9, 041037 | `g_c ~ 0.675` | Numerical iPEPS and DMRG estimates for the dimer-to-plaquette transition | Non-rigorous numerical transition benchmark |
| Huber, Thompson, Parekh, and Gharibian (2024), [arXiv:2411.04120](https://arxiv.org/abs/2411.04120) | Relaxed minimum `<= -77/188` at `g = 30/47` | Eqs. (17) and (24) swap-operator SDP relaxation (Fig. 3, 16-site torus; relaxation cusp reported at `g = 1/2`) | Certified `-3/8` improves on their relaxed minimum at `g = 30/47` by `>= 13/376` (`~0.03457447`) per site |
| Takahashi et al. (2026), [arXiv:2307.15688v3](https://arxiv.org/abs/2307.15688) | `g_d >= 1/2` (`alpha >= 1`) | Eqs. (115)-(117), Fig. 9 (`J = 1`, diagonal weight `2 alpha`, `g = 1/(2 alpha)`) | Confirms exact triangle control and finite vs. bulk distinction |
| OpenRSI-Physics D20 (Nov 25, 2026), [D20 record](https://openrsi.foundation/openrsi-physics/discoveries/D20/) | `g_d >= 63/100` (`0.6300`) | 18-site cluster certificate on even periodic `L x L` tori (`L >= 6`) | Strictly beaten by exact `39/4700` (`~+0.00830`, `~18.4%` of remaining gap to `0.675`), plus `L = 4` (`4 x 4` torus) certified and uniform gap `Delta_L(63/100) >= 13/1000` |
| McBee (Dec 25, 2026), [10.5281/zenodo.25643697](https://doi.org/10.5281/zenodo.25643697) | `g_d <= 697/1000` (`0.6970`) | Certified variational upper bound on the dimer-phase boundary | Tightest certified upper bound complementing our lower bound (`30/47 <= g_d <= 697/1000`) |
| **This work (Dec 29, 2026)** | **`g_d >= 30/47` (`~0.63829787`)** | **Exact integer 18-site dual certificate (`L >= 6` and bulk) + direct exact 16-site `4 x 4` torus certification** | **Exact `e_0(g) = -3/8` and unique ground state `|D>` for all `0 <= g <= 30/47` and all even `L >= 4`** |

## Convention Notes

- **Spin normalization:** Each spin-1/2 operator satisfies `S_i = sigma_i / 2`, so `S_i . S_j` has eigenvalues `-3/4` (singlet) and `+1/4` (triplet). In these units, the exact dimer-singlet product state `|D>` has energy `-3/4` per dimer, or `-3/8 = -0.375` per site.
- **Huber et al. (2024) conversion:** With swap variables `x_ij` and Gram entries `M_ii = 3`, `M_ij = 2 x_ij - 1`, we have `S_i . S_j = M_ij / 4`. Minimizing the Heisenberg energy `sum w_ij S_i . S_j` is equivalent to maximizing the weighted singlet-projector objective in Eqs. (17) and (24).
- **Public catalog check:** As of 2026-12-29, the public benchmark listing at [lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary) listed `g_d > 0.63` (lower) and `g_d < 0.7050` (upper) as active target thresholds. Only public summary metadata from OpenRSI-Physics D20 was consulted; no gated proof files or witness data from D20 were accessed.
