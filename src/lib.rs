//! # cfd-rs
//!
//! Computational Fluid Dynamics in Rust: Navier-Stokes, Euler equations,
//! Lattice Boltzmann (D2Q9), vortex methods, advection-diffusion, and
//! potential flow.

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
