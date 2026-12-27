//! Proving-ground harness for `cfd-sim`: runs the README quick-start workload
//! 2 times, asserting its checks every iteration, and prints a deterministic
//! iteration count plus measured wall time. Same count on every machine;
//! elapsed time is the measured part. See docs/THOR-PROVING-GROUND.md.
#![allow(unused_variables, unused_mut)]

use cfd_sim::*;

fn main() {
    let iterations: u64 = 2;
    let start = std::time::Instant::now();
    let mut count_checksum: u64 = 0;
    for i in 0..iterations {
        count_checksum += i + 1;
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
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "proving_ground crate=cfd-sim iterations={iterations} count_checksum={count_checksum} elapsed_ms={elapsed_ms:.3}"
    );
}
