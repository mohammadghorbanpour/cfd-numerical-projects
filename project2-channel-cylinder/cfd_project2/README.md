# CFD Project 2 — Reconstruction & Verification

**Steady-state flow in a 2-D channel containing a cylinder**
(ψ–ζ formulation, non-uniform grid, Gauss–Seidel vs SOR)
Reconstructed from the project PDF (`uploads/2.pdf`) and verified against
every solver number printed in it.

**Addendum: advanced solvers** — SLOR, SLOR+ADI and multigrid added as
alternatives that solve *exactly the same discrete problems* (same mesh,
stencils, BCs and unknown sets as the PDF listing; only the algorithm
changes). See ["Advanced solvers"](#advanced-solvers-slor--adi--multigrid)
below.

---

## Files

| File | Purpose |
|---|---|
| `project2.m` | **Faithful, parameterized reconstruction of the PDF listing.** One code path; `omega = 1` reproduces the GS listing exactly, `omega = 1.2 / omegaP = 1.6` the SOR listing. Runs in MATLAB and Octave. Saves all report figures as PNGs. |
| `project2_adv.m` | **Advanced solvers (MATLAB/Octave mirror):** `project2_adv('SLOR' | 'ADI' | 'MG' | 'GS')` — line-SOR (Thomas tridiagonal), Peaceman–Rachford ADI, and geometric multigrid V(2,2) for both the ψ–ζ loop and the pressure solve. Cross-validated against the Python port to ≤ 1e-10 relative. |
| `port_adv.py` | Python/numba development + benchmark version of the advanced solvers (all kernels mirror `project2_adv.m`). |
| `bench_ladder.py` | Full benchmark ladder (both problems × all solvers) → `results/bench_ladder.txt`. |
| `verify_project2.m` | MATLAB driver: cross-checks every PDF number (28206 / 29005 / 14604 iterations, divergence of SOR ω=1.2, etc.). ~1–2 min in MATLAB. |
| `crosscheck_octave.m` | 60-iteration bitwise cross-check of `project2.m` against the Python port. |
| `port_p2.py` | Bit-faithful Python/numba port of `project2.m` (same expressions, same operation order) used to run the full verification quickly. |
| `results/summary.txt` | **Full verification report** — checkpoint-by-checkpoint comparison with the PDF. |
| `results/bench_ladder.txt` | Advanced-solver benchmark ladder (iterations, wall time, field differences vs the GS reference). |
| `results/results.csv` | Machine-readable results incl. the ω-stability study. |
| `results/fig01..fig12_*.png` | Mesh, profiles, contour figures (mirror of PDF pp. 25–35), regenerated from the verified solution. |
| `results/fig13/fig14_convergence_*.png` | GS vs SOR convergence histories. |
| `results/fig15_advanced_solvers.png` | Convergence histories + iteration-count ladder for all advanced solvers. |
| `results/fields.npz` | Final fields (ψ, ζ, p, u, v) and residual histories. |

---

## Verification methodology

1. **Reconstruction** — every line transcribed from the PDF; the GS and SOR
   listings were diffed against each other (they differ only in relaxation).
2. **Transcription proof** — `project2.m` run in Octave and the port agree to
   ~10⁻¹¹ relative after 60 coupled iterations (residual last-ulp differences
   come only from `tanh/cos/sin` in mesh generation, different libm).
3. **Reproduction proof** — the port reproduces the PDF's printed outputs:
   iteration counts and *every* 1000-iteration residual checkpoint (71 values),
   all matching to the 4 printed digits (see `results/summary.txt`).

## Headline results

| Quantity | PDF | This verification |
|---|---|---|
| ψ–ζ "SOR" iterations (p.19) | 28,206 | **28,206 — exact**, and all 28 checkpoints match → the run was **ω = 1 (Gauss–Seidel)** |
| GS pressure iterations (p.14) | 29,005 | 29,006 (+1 iteration, libm last-ulp noise) |
| SOR(ωP=1.6) pressure iterations (p.23) | 14,604 | **14,604 — exact** |
| GS ψ–ζ "resolved in 1 iteration" (p.10) | 1 | artifact — GS was run on already-converged fields (workspace reuse) |
| SOR ψ–ζ with ω = 1.2 **as printed** | (implied converged) | **DIVERGES** — residual → ∞ at ~iteration 3,400 |
| Physics | — | max ψ = 0.100000 (=U0·H, mass conserved), max u = 1.80, min p = −0.225 |

### ω-stability study (ψ–ζ solver, tol 1e-6)

| Relaxation | ω | Result |
|---|---|---|
| joint (ψ+ζ+wall, as printed) | 1.2 | diverges @ ~3,385 |
| joint, wall unrelaxed | 1.05 … 1.3 | all diverge (1.05 lasts 54k, then diverges) |
| ψ only | 1.2 … 1.9 | all diverge |
| ζ only (wall unrelaxed) | **1.05** | **converges, 26,870 iters (only 5% faster)** |
| ζ only | ≥ 1.1 | stalls / diverges |

**Why:** the Thom wall-vorticity BC, ζ_w = −2(ψ_int−ψ_w)/dn², sits on a
strongly stretched grid where dn is tiny near the cylinder; any over-relaxed
overshoot of ψ there is amplified by 1/dn² into the ζ field. The coupled
point-iteration is therefore only stable at ω = 1 — Gauss–Seidel is the right
solver for the ψ–ζ system in this scheme.

**Where SOR does pay off:** the pressure Poisson solve (linear, well-conditioned):
ωP = 1.6 → 14,604 vs 29,005 iterations, a genuine **1.98× speedup**
(an ωP sweep around 1.8–1.9 would likely do even better).

---

## Advanced solvers (SLOR + ADI + multigrid)

Same discrete problems (identical mesh, stencils, BCs, unknown sets —
including the pressure skip-layer rule and Thom wall vorticity); only the
linear-solver algorithm changes. Every method converges to the verified GS
reference solution (field differences at the 1e-2 tolerance level, the same
band in which the PDF's own SOR and GS pressure fields differ).

### Benchmark ladder (tol = 1e-6, 121×101 grid)

**Pressure Poisson** (reference: point GS 29,006 iterations, PDF p.14):

| Solver | Iterations | vs GS | wall time |
|---|---|---|---|
| point GS (ω=1) | 29,006 | 1.0× | 5.8 s |
| point SOR (ω=1.6) — as printed in PDF | 14,604 | 2.0× | 2.6 s |
| SLOR-x (ω=1.0) | 20,970 | 1.4× | 9.1 s |
| SLOR-x (ω=1.7) | 8,073 | 3.6× | 3.1 s |
| SLOR-x (ω=1.9) | **4,857** | **6.0×** | **1.8 s** |
| ADI, ρ-cycle m=6, ρ_min=1e4 | 5,568 | 5.2× | 6.3 s |
| Multigrid V(2,2) | **765 cycles** | **38×** | 4.2 s |

**ψ–ζ outer loop** (reference: point GS 28,206 outer iterations, PDF p.19):

| Solver | Outer iterations | wall time |
|---|---|---|
| point GS (ω=1) | 28,206 | 13.6 s |
| SLOR-xy (ω=1.9) | 11,607 | 13.1 s |
| ADI (ρ=1e7 + near-wall clean) | 11,647 | 19.5 s |
| MG V(2,2) per outer iteration | **10,883** | 59.9 s |

### Findings

1. **Pressure:** SLOR(1.9) is the wall-clock winner (6× fewer iterations
   than GS); multigrid needs the fewest iterations by far (765 V-cycles,
   each worth ~5 line sweeps). The MG convergence factor is ~0.98/cycle —
   far from the textbook 0.1–0.2 — because of (i) the tanh-stretched grid
   (semi-coarsening degrades coarse-grid fidelity), (ii) Neumann BCs
   eliminated by one-sided formulas, and (iii) an extremely stiff source
   spike at the inlet–top corner (|S| ≈ 6·10⁵ in cells 1.2·10⁻³ wide).
   The same corner stiffness is what makes the *point* solvers need 29k
   iterations; on uniform test grids the identical machinery converges at
   ×0.05–0.16 per cycle.
2. **ψ–ζ:** every ψ-solver upgrade plateaus at ~11–12k outer iterations —
   the bottleneck is the *explicit vorticity march* (and the Thom wall
   update), not the ψ solve. The best ψ solver per outer iteration (MG)
   only buys ~3% fewer outer iterations at ~10× the per-iteration cost.
   ω over-relaxation of the ψ lines barely matters for the same reason.
3. **ADI on stretched grids is a stability problem, not a speed problem:**
   the Peaceman–Rachford half-step treats the cross-direction coupling
   explicitly, and near the inlet a_x ≈ 5·10⁷ while b_y ≈ 3.6·10⁵. With
   ρ below ~10⁴ the amplification |a_x−ρ|/|b_y−ρ| ≈ 140 per half-step —
   the pair diverges catastrophically (10⁵⁶ within 400 iterations). The
   PDF grid therefore needs ρ_min ≈ 10⁴ for the pressure solve (ρ-cycle
   m=6 up to √(λ_max,H·λ_max,V)) and ρ ≥ 10⁷ with two near-wall point
   sweeps per outer iteration for the ψ–ζ loop: the PR pair leaves
   high-frequency noise near the cylinder which the Thom formula
   (1/dn² ≈ 10⁷) would otherwise amplify into the ζ field.
4. **Multigrid details that mattered** (geometric MG, rediscretized coarse
   operators, semi-coarsening of the stretched grid):
   * restriction must be **full weighting** — Pᵀ with row sums 4 paired
     with rediscretized coarse operators overshoots corrections ×4 and
     diverges;
   * prolongation/restriction use **distance-weighted** interpolation
     (tanh-stretched odd nodes are far from midway); reads at the last
     coarse column must be guarded (a zero-weight out-of-bounds read can
     still yield NaN: 0 × garbage = NaN);
   * on the pressure problem the eliminated Neumann BCs must be refreshed
     **before** the sweeps, not after — updating them after re-breaks the
     boundary-adjacent rows the sweeps just solved, leaving an
     O(a·Δp_bnd) ≈ 10⁵ residual that pollutes the restricted residual;
   * on the ψ problem the outlet extrapolation is a *relation*, so the
     coarse-grid error must satisfy its homogeneous version (applying it
     to e each round improves the cycle from ×0.85 to ×0.75).

### How to run

```matlab
>> r = project2_adv('SLOR');                % omega 1.9 both problems
>> r = project2_adv('ADI');                 % rho 1e7 (psi-zeta), cycle m=6/1e4 (pressure)
>> r = project2_adv('MG');                  % V(2,2), 5 levels
>> r = project2_adv('GS');                  % reference
>> r = project2_adv('SLOR', struct('omega',1.7, 'save_figs', true));
```

```bash
python3 bench_ladder.py                     # full ladder -> results/bench_ladder.txt
```

`project2_adv.m` was cross-validated against `port_adv.py`: identical
20-iteration runs agree to ≤ 2.5·10⁻¹⁰ relative on ψ, ζ and p for all
four solvers (GS agrees to 10⁻¹⁵).

---

## How to run

```matlab
% MATLAB (fast, ~1 min):
>> verify_project2                 % full cross-check vs the PDF numbers

% or manually:
>> r = project2('GS', 1.0, 1.0, 'out_gs', struct('save_figs', true));   % the run behind the PDF numbers
>> r = project2('SOR', 1.2, 1.6, 'out_sor');                            % diverges, as documented
```

```bash
# Python port (fast, reproduces everything):
python3 port_p2.py            # full verification + figures + report
python3 port_p2.py crosscheck 60   # bitwise cross-check fields
```

## Compatibility notes (Octave vs MATLAB)

* `turbo` colormap → falls back to `jet` where unavailable;
* `clim` → `caxis`; `prctile` → built-in `pctile` helper;
* figures are saved as PNGs (headless-friendly);
* Octave without JIT runs the loops ~100× slower than MATLAB — use the
  Python port for full runs, or `project2.m` in MATLAB.
