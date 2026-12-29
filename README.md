# CFD Numerical Projects

Three computational fluid dynamics course projects, from writing solvers from scratch to commercial CFD analysis.

Coursework from Mechanical Engineering at the University of Tehran.

## Projects

### 1. Blasius boundary layer (`project1-blasius-boundary-layer/`)
Derivation of the Prandtl boundary-layer equations and Blasius similarity solution, solved with the Keller-box scheme: first-order reduction, midpoint finite differences, Newton linearization, and a block-Thomas solver. Uniform and non-uniform (geometric stretching) meshes and several initial guesses are compared for convergence and mesh independence (`initialguesses.md` tabulates iterations and errors; the exponential guess is selected in the report).
- `P1.m`, `initialguesses.m`, `guide.m` — MATLAB solvers (converted from `.mlx` Live Scripts)
- `P-1.tex`, `Matrix.tex` — full derivation and report source

### 2. Steady channel flow past a cylinder (`project2-channel-cylinder/`)
Steady 2-D incompressible flow in streamfunction–vorticity (ψ–ζ) form on a non-uniform grid, comparing Gauss–Seidel, SOR, SLOR and SLOR+ADI iterative solvers.
- `GS.m`, `SOR.m`, `SLOR.m`, `SLORADI.m` and variants — MATLAB solvers (converted from `.mlx`)
- `cfd_project2/` — a verified Python (Numba) port of the MATLAB code plus advanced solvers (SLOR, Peaceman–Rachford ADI, geometric multigrid), benchmark ladder and verification scripts; see its own README. `results/results.csv` holds benchmark results.
- `P-2.tex`, `steady_vorticity_report.tex` — report sources

### 3. Turbulent baffled channel (`project3-baffled-channel/`)
ANSYS Fluent simulation of turbulent air flow (Re = 88,000, standard k–ε, steady/incompressible/isothermal) through a 2-D channel (H = 15 cm, L = 110 cm) with three alternating baffles. `baffled_channel_results_analysis.md` is the extracted text of the results analysis: streamline redirection around the baffles, acceleration in the restricted passages (velocity scale reaching ≈50 m/s), separation/recirculation behaviour, skin-friction and velocity-profile analysis. The original report with figures and the ANSYS case files remain in Drive (binary files are not hosted here).

## Running
MATLAB scripts run directly in MATLAB (or GNU Octave for most). Python port: `pip install numpy numba`, then run the scripts in `project2-channel-cylinder/cfd_project2/`. Reports compile with a standard LaTeX distribution.

## Notes
`.m` files were converted from MATLAB Live Scripts (`.mlx`) so the code is readable on GitHub; narrative text became comments. Figures, PDFs and ANSYS binaries are excluded.
