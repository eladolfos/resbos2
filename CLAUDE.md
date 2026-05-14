# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

ResBos2 is a C++11/17 Monte Carlo program for computing fully differential cross-sections for particle physics processes (Drell-Yan, Higgs, diboson) including soft gluon resummation effects via the CSS/CFG formalism.

## Build

```bash
mkdir build && cd build
cmake .. [-DCMAKE_OPTIONS]
make -jN
make install
```

Debug build (enables tests):
```bash
cmake -DCMAKE_BUILD_TYPE=DEBUG ..
```

Key CMake flags: `USE-ROOT`, `USE-YODA`, `USE-GZIP`, `USE-MPI`, `USE-OPENMP`, `PYEXT`, `FITTING`

Required dependencies: C++11/17, LHAPDF, Hoppet, Threads  
Optional: ROOT (histogramming/fitting), YODA, GZIP, MPI, FFTW

## Running

```bash
./resbos [-i config_file.config] [-o output_folder] [-s seed] [-v verbosity]
```

See `resbos.config` in the repo root for a full example configuration with all available parameters.

## Testing

Unit tests run per module from the build directory:
```bash
cd _build/
./tests/Utilities/testUtilities
./tests/Beam/testBeam
./tests/Process/testProcess
./tests/Calculation/testCalculation
```

Integration tests:
```bash
./tests/IntegrationTests/IntegrationTest
./tests/IntegrationTests/IntegrationTest --gtest_filter=BeamUtility.*
```

Test framework is Google Test (GMock). Coverage via `gcovr`.

## Architecture

The codebase is split into five CMake library targets that reflect the physics structure:

### `ResbosUtilities`
Numerical infrastructure: Vegas Monte Carlo integrator, adaptive/Gaussian-Kronrod quadrature, 1D/2D/3D interpolation grids, FFT (fftwpp), random numbers, thread pool, configuration parsing (`IO::Settings` via `ConfigParser`), logging (loguru), and math types (`FourVector`, `ThreeVector`).

### `ResbosBeam`
PDF management via LHAPDF, Hoppet Fortran interface (`HoppetInterface`), and convolution calculations for splitting functions. `Beam` aggregates PDF and collision kinematics.

### `ResbosProcess`
Hard scattering implementations for each supported process (DrellYan variants, Higgs, ZZ, AA, HJ). Each process subclass handles matrix element evaluation, phase space generation, and electroweak couplings (`Electroweak`).

### `ResbosCalculation`
Cross-section calculation types, all inheriting from `ResBos::Calculation`:
- `Resummation` — CSS/CFG soft gluon resummation (b-space integral)
- `Asymptotic` — asymptotic expansion of the resummed piece
- `DeltaSigma` — fixed-pT integral of the asymptotic expansion
- `Perturbative` — fixed-order (LO)
- `YPiece` — non-asymptotic Y-term (fixed-order minus asymptotic)
- `WmA` — resummed minus asymptotic (MCFM interface)
- `Total` — resummed + Y-term combined

A factory pattern in `ResBos2.cc` selects the calculation type from the `XSec` config key. `Grid2D`/`Grid3D` with `GridIO` allow pre-generated grids to skip the b-space integral per phase-space point (controlled by `-g/--gridGen` flag).

### `ResbosUser`
User-overridable cuts (`UserCuts`) and histograms (`UserHistograms`). `Event` bridges kinematics to histogram filling and optional LHE file output.

### Main entry point
`src/main.cc` — CLI11 argument parsing, MPI initialization, logging setup → constructs `ResBos2` and dispatches to the selected calculation.

## Key Configuration Parameters

The `XSec` field in `resbos.config` selects the calculation mode:
`Resummation | Asymptotic | DeltaSigma | FixedOrder | YTerm | WmA | Total`

The `mode` field selects the run mode: `MCFull` (full phase space) or `GridGen` (generate interpolation grids).

Available processes: `DrellYan`, `ZU`, `ZD`, `Z0`, `A0`, `WPlus`, `WMinus`, `Higgs`, `ZZ`, `AA`, `HJ`

## Code Conventions

- Headers live in `include/ResBos/`, sources in `src/<Module>/`
- Namespace `ResBos::` for physics classes; `IO::` for I/O; `Utility::` for numerical tools
- C++17 features used throughout; Fortran interop via `extern "C"` in `HoppetInterface`
- Template-heavy compilation — CMake sets high constexpr depth and operator limits
