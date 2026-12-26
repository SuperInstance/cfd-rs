//! Advection-diffusion equation solver.
//!
//! Solves ∂φ/∂t + u·∇φ = D·∇²φ
//! using operator splitting: advection (upwind) + diffusion (central).

use nalgebra::DVector;
use serde::{Deserialize, Serialize};

/// Advection-diffusion solver on a 2D uniform grid.
#[derive(Clone, Serialize, Deserialize)]
pub struct AdvectionDiffusionSolver {
    /// Scalar field φ [ny * nx]
    pub phi: DVector<f64>,
    /// Velocity field u (x-component) [ny * nx]
    pub velocity_x: DVector<f64>,
    /// Velocity field v (y-component) [ny * nx]
    pub velocity_y: DVector<f64>,
    /// Diffusion coefficient
    pub diffusivity: f64,
    /// Grid dimensions
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    pub length_x: f64,
    pub length_y: f64,
    pub time: f64,
}

impl AdvectionDiffusionSolver {
    /// Create a new solver.
    pub fn new(nx: usize, ny: usize, diffusivity: f64, length_x: f64, length_y: f64) -> Self {
        let n = nx * ny;
        Self {
            phi: DVector::zeros(n),
            velocity_x: DVector::zeros(n),
            velocity_y: DVector::zeros(n),
            diffusivity,
            nx,
            ny,
            dx: length_x / nx.saturating_sub(1).max(1) as f64,
            dy: length_y / ny.saturating_sub(1).max(1) as f64,
            length_x,
            length_y,
            time: 0.0,
        }
    }

    #[inline]
    fn idx(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    /// Set uniform velocity field.
    pub fn set_uniform_velocity(&mut self, u: f64, v: f64) {
        for k in 0..self.velocity_x.len() {
            self.velocity_x[k] = u;
            self.velocity_y[k] = v;
        }
    }

    /// Initialize φ with a Gaussian blob centered at (cx, cy).
    pub fn init_gaussian(&mut self, cx: f64, cy: f64, sigma: f64, amplitude: f64) {
        for j in 0..self.ny {
            for i in 0..self.nx {
                let x = i as f64 * self.dx;
                let y = j as f64 * self.dy;
                let r2 = (x - cx) * (x - cx) + (y - cy) * (y - cy);
                let idx = self.idx(i, j);
                self.phi[idx] = amplitude * (-r2 / (2.0 * sigma * sigma)).exp();
            }
        }
    }

    /// Compute Peclet number (ratio of advection to diffusion).
    pub fn peclet_number(&self, characteristic_length: f64) -> f64 {
        let u_max = self
            .velocity_x
            .iter()
            .cloned()
            .fold(0.0f64, |a, b| a.max(b.abs()));
        let v_max = self
            .velocity_y
            .iter()
            .cloned()
            .fold(0.0f64, |a, b| a.max(b.abs()));
        let vel_max = u_max.max(v_max);
        vel_max * characteristic_length / self.diffusivity.max(1e-20)
    }

    /// Compute stable time step.
    pub fn stable_dt(&self, cfl: f64) -> f64 {
        let u_max = self
            .velocity_x
            .iter()
            .cloned()
            .fold(0.0f64, |a, b| a.max(b.abs()));
        let v_max = self
            .velocity_y
            .iter()
            .cloned()
            .fold(0.0f64, |a, b| a.max(b.abs()));
        // Advective and diffusive rates of the explicit step add up.
        let spread = 2.0 * self.diffusivity * (self.dx.powi(-2) + self.dy.powi(-2));
        let carry = u_max / self.dx + v_max / self.dy;
        1.0 / (carry / cfl + spread).max(1e-10)
    }

    /// Advance one step with upwind advection and central diffusion.
    /// Grids smaller than 3 by 3 have no interior and are left as they are.
    pub fn step(&mut self, dt: f64) {
        if self.nx < 3 || self.ny < 3 {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dx = self.dx;
        let dy = self.dy;
        let d = self.diffusivity;
        let mut new_phi = self.phi.clone();

        for j in 1..ny - 1 {
            for i in 1..nx - 1 {
                let k = self.idx(i, j);
                let phi_ij = self.phi[k];
                let u = self.velocity_x[k];
                let v = self.velocity_y[k];

                // Upwind advection
                let dphidx = if u >= 0.0 {
                    (phi_ij - self.phi[self.idx(i - 1, j)]) / dx
                } else {
                    (self.phi[self.idx(i + 1, j)] - phi_ij) / dx
                };
                let dphidy = if v >= 0.0 {
                    (phi_ij - self.phi[self.idx(i, j - 1)]) / dy
                } else {
                    (self.phi[self.idx(i, j + 1)] - phi_ij) / dy
                };

                // Central diffusion
                let laplacian = (self.phi[self.idx(i + 1, j)] - 2.0 * phi_ij
                    + self.phi[self.idx(i - 1, j)])
                    / (dx * dx)
                    + (self.phi[self.idx(i, j + 1)] - 2.0 * phi_ij + self.phi[self.idx(i, j - 1)])
                        / (dy * dy);

                new_phi[k] = phi_ij + dt * (-u * dphidx - v * dphidy + d * laplacian);
            }
        }

        // Zero-flux boundary conditions
        for i in 0..nx {
            new_phi[self.idx(i, 0)] = new_phi[self.idx(i, 1)];
            new_phi[self.idx(i, ny - 1)] = new_phi[self.idx(i, ny - 2)];
        }
        for j in 0..ny {
            new_phi[self.idx(0, j)] = new_phi[self.idx(1, j)];
            new_phi[self.idx(nx - 1, j)] = new_phi[self.idx(nx - 2, j)];
        }

        self.phi = new_phi;
        self.time += dt;
    }

    /// Advance multiple steps.
    pub fn advance(&mut self, dt: f64, steps: usize) {
        for _ in 0..steps {
            self.step(dt);
        }
    }

    /// Total mass (integral of φ).
    pub fn total_mass(&self) -> f64 {
        self.phi.iter().map(|&p| p * self.dx * self.dy).sum()
    }

    /// Maximum value of φ.
    pub fn max_phi(&self) -> f64 {
        self.phi.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
    }

    /// Minimum value of φ.
    pub fn min_phi(&self) -> f64 {
        self.phi.iter().cloned().fold(f64::INFINITY, f64::min)
    }
}
