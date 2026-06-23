# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Repository Overview

CFD Julia is an educational module of 22 progressively-numbered directories that teach computational fluid dynamics using the Julia programming language. The accompanying paper is "CFD Julia: A Learning Module Structuring an Introductory Course on Computational Fluid Dynamics" (Pawar & San, Fluids 2019).

The full paper text is at `fluids-04-00159-v2/full.md` — consult it as the primary reference for mathematical formulation and numerical method details.

## How to Run

Each module is a self-contained Julia program. To run any solver:

```bash
cd <module_directory>
julia <main_script>.jl
```

There is **no** `Project.toml` or `Manifest.toml`. Required packages must be installed manually:
- `FFTW` — for FFT-based Poisson solvers (modules 12–22)
- `PyPlot` / `Plots` — for plotting (requires Python + matplotlib)
- `DelimitedFiles` — for reading/writing CSV/TXT data (stdlib)
- `Printf` — formatted I/O (stdlib)

### Compatibility Note

The code was written for Julia ~1.0–1.3 (2018–2019). Two packages have been removed from the General registry:
- **`CPUTime`** — replace `@CPUelapsed` / `CPUTime.@elapsed` with Base Julia's `@elapsed` or `@timed`
- **`ASTInterpreter2`** — replace `clearconsole()` calls with `print("\033[2J")` or just delete them

When answering questions about errors running this code, check for these compatibility issues first.

## Two-Phase Execution Pattern

Every module follows the same workflow:

1. **Solver phase** — the main `.jl` script computes the numerical solution and writes results to text files (`field_final.csv`, `output.txt`, `solution.txt`, `residual_plot.txt`, etc.)
2. **Plotting phase** — a separate `plotting.jl` (or `plotting2.jl`) reads those text files and generates PDF/PNG figures

Both phases must be run sequentially. The solver must complete before the plotting script can read its output files.

## Module Progression (Numerical Methods Curriculum)

The 22 modules build on each other in a deliberate teaching sequence:

| Tier | Modules | PDE Type | Key Numerical Methods |
|------|---------|----------|-----------------------|
| **Heat Equation** | 01–04 | Parabolic | FTCS, RK3, Crank-Nicolson, Implicit Compact Pade; Thomas algorithm for tridiagonal systems |
| **Burgers (non-conservative)** | 05–06 | Hyperbolic | WENO-5, CRWENO-5; Dirichlet (ghost points via linear extrapolation) vs. periodic BC (cyclic Thomas / Sherman-Morrison) |
| **Burgers (conservative)** | 07–08 | Hyperbolic | Flux splitting (Lax-Friedrichs) + WENO-5; Rusanov Riemann solver |
| **1D Euler** | 09–11 | Compressible | Roe, HLLC, Rusanov solvers + WENO-5 + RK3; Sod shock tube validation |
| **2D Poisson** | 12–17 | Elliptic | FFT direct (periodic), FST direct (Dirichlet), spectral, Gauss-Seidel, Conjugate Gradient, V-cycle multigrid |
| **2D Incompressible NS** | 18–22 | Mixed | Vorticity-streamfunction; Arakawa Jacobian; RK3, hybrid RK3/CN; pseudospectral with 3/2 and 2/3 dealiasing |

## Reusable Code Blocks Across Modules

Code is deliberately self-contained (no shared library), but the following patterns are repeated:

- **RK3 time integration** (modules 02, 05–11, 18–20): three-stage TVD Runge-Kutta with coefficients `(1, 3/4+1/4, 1/3+2/3)`. The three-substep pattern with intermediate `rhs()` calls is identical.
- **Thomas algorithm** (`tdma` / `tdms`): used in modules 03, 04, 06. The `tdms(a,b,c,r,x,s,e)` function expects subdiagonal `a`, diagonal `b`, superdiagonal `c`, RHS `r`, start/end indices `s,e`.
- **Cyclic Thomas algorithm** (`ctdms`): used in modules 05, 06 for periodic BC. Wraps regular Thomas + Sherman-Morrison formula.
- **WENO-5 reconstruction** (`wcL`/`wcR` + `wenoL`/`wenoR`): modules 05–11. Smoothness indicators β₀,β₁,β₂ (Eq. 38–40 in the paper), optimal weights `d₀ᴸ=1/10, d₁ᴸ=3/5, d₂ᴸ=3/10`, ε=10⁻⁶.
- **Arakawa Jacobian** `J(ω,ψ)`: modules 18–20. Three-part formula averaging `J1+J2+J3` (Eq. 137–139), coefficient `gg = 1/(4ΔxΔy)`, `hh = 1/3`.
- **FFT-based Poisson solver**: modules 12, 19 (periodic). Forward FFT → divide by `(2cos(2πm/Nx)-2)/Δx² + (2cos(2πn/Ny)-2)/Δy²` → inverse FFT.
- **FST-based Poisson solver**: modules 14, 18 (Dirichlet). `FFTW.r2r(data, FFTW.RODFT00)` for sine transforms.
- **Vorticity boundary condition (Jensen formula)**: module 18. `w[1,j] = (-4*s[2,j] + 0.5*s[3,j])/dx²` for walls (second-order one-sided).

## Julia-Specific Patterns

- **1-indexed arrays**: all domain arrays store `u[1]` at the left boundary and `u[nx+1]` at the right boundary. Ghost points wrap as `u[-2]=u[n-1]`, `u[-1]=u[n]`, `u[n+2]=u[2]`, `u[n+3]=u[3]` for periodic BC.
- **FFT storage convention**: wavenumber arrays use `kx[1:nx/2]` for non-negative wavenumbers (0 to `nx/2-1`) and `kx[nx/2+1:end]` for negative wavenumbers (`-nx/2` to `-1`). The zero-wavenumber `kx[1]` is set to a small epsilon to avoid division by zero.
- **Complex arrays for FFT**: forward FFT operates on `Array{ComplexF64}(undef, nx, ny)`; results are cast back to real with `real(ifft(...))`.
- **Performance comparison**: module 19 contains Python versions (`Python/` and `Python_Vectorized/`) for cross-language benchmarking. The Julia version is ~200x faster than non-vectorized Python, ~3x faster than vectorized NumPy Python.
