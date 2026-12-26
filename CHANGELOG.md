# Changelog

## 0.2.0

Fixed
- Advection-diffusion: the "SUPG" term was wrong and changed the time scale,
  even for pure diffusion. It is removed.
- Euler: the energy flux left out the pressure work. Stable time step now
  accounts for both directions.
- Lattice Boltzmann: mass was not conserved around obstacles.
- `friction_factor_pipe` returned 64 for any Re below 1.
- 1-D `stable_dt` ignored negative velocities.
- Panics on grids smaller than 3 cells; NaN velocity at a coreless vortex.

Changed
- Euler boundaries are zero-gradient instead of fixed at the initial values.
- `FlowRegime::Unknown` is new. A NaN Reynolds number was called turbulent.
- The package is `cfd-sim`; the README now says so.
- Licence is MIT only, as the LICENSE file says.
