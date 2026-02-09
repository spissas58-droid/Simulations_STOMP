# Simulations_STOMP

A prototype **C++** 3D, slightly-compressible, multi-phase, multi-component compositional subsurface reservoir simulator for **CO2-EOR** studies.

## Implemented solver scope

- 3D Cartesian finite-volume grid with anisotropic permeability and transmissibility connectivity.
- Slightly-compressible water/oil/gas fluid model with pressure-dependent viscosity.
- Pseudo-compositional transport with components: `CO2`, `C1`, `C10`, `H2O`.
- Simplified pressure-dependent flash using K-values and a Rachford-Rice solve per cell.
- Injector/producer source terms with configurable injection composition.
- Sequential strategy:
  1) pressure solve on total mobility,
  2) explicit compositional transport + saturation update.

> This is a baseline solver scaffold intended for iterative improvements (EOS, gravity/capillary terms, fully implicit nonlinear solve, adaptive timestep control).

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

## Run the CO2-EOR example

```bash
./build/run_co2_eor
```

It prints time-history diagnostics every 10 days (`p_avg`, `sg_avg`, `zco2_avg`).

## Project layout

- `include/stomp/grid.hpp` / `src/grid.cpp` - grid and connectivity
- `include/stomp/fluids.hpp` / `src/fluids.cpp` - fluid properties and flash
- `include/stomp/solver.hpp` / `src/solver.cpp` - simulator state + solver loop
- `examples/run_co2_eor_case.cpp` - synthetic CO2-EOR case
