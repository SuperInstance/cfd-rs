//! # cfd-rs
//!
//! Computational Fluid Dynamics in Rust: Navier-Stokes, Euler equations,
//! Lattice Boltzmann (D2Q9), vortex methods, advection-diffusion, and
//! potential flow.
//!
//! # Example
//!
//! ```
//! //! Basic example for `cfd-sim`, from the README quick-start (verified as a doctest where the crate includes it).
//! #![allow(unused_variables, unused_mut)]
//!
//! use cfd_sim::*;
//!
//! fn main() {
//!     // 1D Navier-Stokes (Burgers' equation)
//!     let mut ns = NavierStokes1D::new(100, 0.01, 1.0);
//!     ns.init_sine(1.0);
//!     let dt = ns.stable_dt(0.5);
//!     ns.advance(dt, 100);
//!
//!     // 2D Navier-Stokes with Taylor-Green vortex
//!     let mut ns2d = NavierStokes2D::new(32, 32, 0.01, 1.0, 1.0);
//!     ns2d.init_taylor_green(1.0);
//!     ns2d.advance(0.001, 100, 50);
//!
//!     // Lattice Boltzmann D2Q9
//!     let mut lbm = LatticeBoltzmannD2Q9::new(50, 50, 0.8);
//!     lbm.init_equilibrium(1.0, 0.1, 0.0);
//!     lbm.add_rectangular_obstacle(20, 20, 30, 30);
//!     lbm.advance(200);
//!
//!     // Vortex dynamics
//!     let mut sys = VortexSystem::new();
//!     sys.add_vortex(0.0, 0.5, 1.0);
//!     sys.add_vortex(0.0, -0.5, -1.0);
//!     sys.advance(0.01, 50);
//!
//!     // Lid-driven cavity
//!     let mut cavity = LidDrivenCavity::new(32, 100.0, 1.0);
//!     let dt = cavity.stable_dt(0.3);
//!     cavity.advance(dt, 500, 50);
//!     println!("cfd-sim basic example ok");
//! }
//! ```
//!

pub mod advection_diffusion;
pub mod cavity;
pub mod euler;
pub mod flow_regime;
pub mod lattice_boltzmann;
/// Compiles the README example.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;

pub mod navier_stokes;
pub mod potential;
pub mod vortex;

pub use advection_diffusion::AdvectionDiffusionSolver;
pub use cavity::LidDrivenCavity;
pub use euler::EulerSolver;
pub use flow_regime::{FlowRegime, ReynoldsNumber};
pub use lattice_boltzmann::LatticeBoltzmannD2Q9;
pub use navier_stokes::{NavierStokes1D, NavierStokes2D};
pub use potential::{StreamFunction, VelocityPotential};
pub use vortex::{PointVortex, VortexSheet, VortexSystem};
