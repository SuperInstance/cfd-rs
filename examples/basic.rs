//! Basic example for `cfd-sim`, from the README quick-start (verified as a doctest where the crate includes it).
#![allow(unused_variables, unused_mut)]

use cfd_sim::*;

fn main() {
    // 1D Navier-Stokes (Burgers' equation)
    let mut ns = NavierStokes1D::new(100, 0.01, 1.0);
    ns.init_sine(1.0);
    let dt = ns.stable_dt(0.5);
    ns.advance(dt, 100);

    // 2D Navier-Stokes with Taylor-Green vortex
    let mut ns2d = NavierStokes2D::new(32, 32, 0.01, 1.0, 1.0);
    ns2d.init_taylor_green(1.0);
    ns2d.advance(0.001, 100, 50);

    // Lattice Boltzmann D2Q9
    let mut lbm = LatticeBoltzmannD2Q9::new(50, 50, 0.8);
    lbm.init_equilibrium(1.0, 0.1, 0.0);
    lbm.add_rectangular_obstacle(20, 20, 30, 30);
    lbm.advance(200);

    // Vortex dynamics
    let mut sys = VortexSystem::new();
    sys.add_vortex(0.0, 0.5, 1.0);
    sys.add_vortex(0.0, -0.5, -1.0);
    sys.advance(0.01, 50);

    // Lid-driven cavity
    let mut cavity = LidDrivenCavity::new(32, 100.0, 1.0);
    let dt = cavity.stable_dt(0.3);
    cavity.advance(dt, 500, 50);
    println!("cfd-sim basic example ok");
}
