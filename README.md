# Solute transport in a sandy porous medium

Two-dimensional simulation of the spreading of a dissolved substance in the
pore water of a saturated sandy soil. The project compares two regimes:

- **pure diffusion**, when the pore water is at rest;
- **advection-dispersion**, when the pore water flows through the sand.

It also covers the visualisation of the results, the parallelisation of the
solver and the analysis of its execution times.

## Model

The sand is described at the continuum (Darcy) scale: each grid cell
contains many grains, whose effect is represented by averaged properties
(porosity, tortuosity, dispersivity) rather than by an explicit pore
geometry. The solute concentration `C(x, y, t)` in the pore water obeys the
advection-dispersion equation

```
dC/dt = div(D grad C) - v . grad C
```

where `v` is the pore-water velocity and `D` the dispersion tensor. Without
flow (`v = 0`), `D` reduces to the molecular diffusion coefficient reduced
by the tortuosity of the medium. With flow, mechanical dispersion
proportional to `|v|` is added, with distinct longitudinal and transverse
dispersivities.

## Numerical method

- Cell-centred finite-volume discretisation on a uniform Cartesian grid.
- Explicit time integration, with a time step bounded by the stability limit
  of the scheme.
- Central differences for dispersion, first-order upwinding for advection.
- Validation against the analytical solution of a Gaussian pulse, through
  grid-convergence studies and mass-conservation checks.

## Parallelisation roadmap

1. Sequential reference implementation.
2. Shared-memory parallelisation with OpenMP.
3. Distributed-memory parallelisation with MPI (domain decomposition with
   halo exchanges).
4. Hybrid MPI + OpenMP version.
5. Optional GPU version.

Performance measurements will be carried out on a workstation and on the
ROMEO supercomputer of the University of Reims Champagne-Ardenne.

## Tools

- C++ for the solver and the benchmarks, built with CMake.
- Google Test, run through CTest, for unit tests and numerical validation.
- Doxygen for the API documentation.
- Python (NumPy, Matplotlib) for post-processing and figures.
- Bash for build, test and benchmark campaigns.

## Repository layout

```
include/porous/   Public C++ headers
src/              C++ sources of the porous library
tests/            GoogleTest unit tests, run through CTest
```

## Build and test

Requirements: a C++17 compiler and CMake 3.20 or newer. GoogleTest is used
when installed, and downloaded automatically otherwise.

```
cmake -S . -B build
cmake --build build -j
ctest --test-dir build --output-on-failure
```
