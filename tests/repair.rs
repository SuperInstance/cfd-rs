use cfd_sim::*;

#[test]
fn pure_diffusion_step_is_the_five_point_stencil() {
    let mut s = AdvectionDiffusionSolver::new(6, 5, 0.01, 1.0, 1.0);
    for (k, v) in s.phi.iter_mut().enumerate() {
        *v = ((k * 7919) % 13) as f64 / 13.0;
    }
    let old = s.phi.clone();
    s.step(0.01);
    for j in 1..4 {
        for i in 1..5 {
            let at = |i: usize, j: usize| old[j * 6 + i];
            let lap = (at(i + 1, j) - 2.0 * at(i, j) + at(i - 1, j)) / (s.dx * s.dx)
                + (at(i, j + 1) - 2.0 * at(i, j) + at(i, j - 1)) / (s.dy * s.dy);
            assert!((s.phi[j * 6 + i] - (at(i, j) + 0.01 * 0.01 * lap)).abs() < 1e-12);
        }
    }
}

/// One step against a plain Lax-Friedrichs step written from the flux vector.
#[test]
fn euler_step_matches_the_flux_form() {
    let (nx, ny, g) = (7, 6, 1.4);
    let mut s = EulerSolver::new(nx, ny, g, 1.0, 1.0);
    for k in 0..nx * ny {
        let r = 1.0 + (k % 5) as f64 * 0.1;
        let (u, v) = ((k % 3) as f64 * 0.2, (k % 4) as f64 * -0.1);
        let p = 1.0 + (k % 7) as f64 * 0.15;
        s.density[k] = r;
        s.momentum_x[k] = r * u;
        s.momentum_y[k] = r * v;
        s.energy[k] = p / (g - 1.0) + 0.5 * r * (u * u + v * v);
    }
    let old: Vec<[f64; 4]> = (0..nx * ny)
        .map(|k| [s.density[k], s.momentum_x[k], s.momentum_y[k], s.energy[k]])
        .collect();
    let flux = |q: [f64; 4], x: bool| {
        let [r, mx, my, e] = q;
        let p = (g - 1.0) * (e - 0.5 * (mx * mx + my * my) / r);
        if x {
            let u = mx / r;
            [mx, mx * u + p, my * u, (e + p) * u]
        } else {
            let v = my / r;
            [my, mx * v, my * v + p, (e + p) * v]
        }
    };
    let dt = 0.01;
    s.step(dt);
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let k = j * nx + i;
            let (l, r, b, t) = (old[k - 1], old[k + 1], old[k - nx], old[k + nx]);
            let got = [s.density[k], s.momentum_x[k], s.momentum_y[k], s.energy[k]];
            for c in 0..4 {
                let want = 0.25 * (l[c] + r[c] + b[c] + t[c])
                    - dt * (flux(r, true)[c] - flux(l, true)[c]) / (2.0 * s.dx)
                    - dt * (flux(t, false)[c] - flux(b, false)[c]) / (2.0 * s.dy);
                assert!((got[c] - want).abs() < 1e-12, "cell {k} component {c}");
            }
        }
    }
}

#[test]
fn shock_tube_stays_one_dimensional() {
    let mut s = EulerSolver::new(40, 5, 1.4, 1.0, 0.1);
    s.init_sod_shock_tube(1.0, 1.0, 0.125, 0.1);
    for _ in 0..40 {
        let dt = s.stable_dt(0.9);
        s.step(dt);
    }
    for i in 0..40 {
        for j in 1..5 {
            assert!(
                (s.density[j * 40 + i] - s.density[i]).abs() < 1e-9,
                "{i} {j}"
            );
        }
        assert!(
            s.density[i] > 0.1 && s.density[i] < 1.01,
            "{}",
            s.density[i]
        );
    }
}

#[test]
fn lattice_boltzmann_keeps_mass_around_obstacles() {
    let mut l = LatticeBoltzmannD2Q9::new(50, 50, 0.8);
    l.init_equilibrium(1.0, 0.1, 0.0);
    l.add_rectangular_obstacle(20, 20, 30, 30);
    l.advance(200);
    assert!((l.total_mass() - 2500.0).abs() < 1e-8, "{}", l.total_mass());
    assert_eq!(l.velocity_at(25, 25), (0.0, 0.0));
}

#[test]
fn friction_and_time_steps() {
    let f = |v: f64| ReynoldsNumber::new(v, 1.0, 1.0).friction_factor_pipe(0.0);
    assert_eq!(f(0.5), 128.0);
    assert_eq!(f(-100.0), 0.64);
    assert!(f(0.0).is_nan() && f(f64::NAN).is_nan());
    let nan = ReynoldsNumber::new(f64::NAN, 1.0, 1.0);
    assert!(!nan.is_turbulent() && !nan.is_laminar());
    assert_ne!(nan.regime(), FlowRegime::Turbulent);
    let mut ns = NavierStokes1D::new(11, 0.0, 1.0);
    ns.velocity.fill(-10.0);
    assert!(ns.stable_dt(0.5) <= 0.5 * ns.dx / 10.0 + 1e-15);
}

#[test]
fn small_grids_and_zero_cores_do_not_break() {
    for n in 0..3 {
        NavierStokes1D::new(n, 0.1, 1.0).step(0.1);
        let mut two = NavierStokes2D::new(n, n, 0.1, 1.0, 1.0);
        two.step(0.1, 3);
        two.vorticity();
        two.divergence();
        AdvectionDiffusionSolver::new(n, n, 0.1, 1.0, 1.0).step(0.1);
        EulerSolver::new(n, n, 1.4, 1.0, 1.0).step(0.1);
        StreamFunction::new(n, n, 1.0, 1.0).velocity();
        StreamFunction::new(n, n, 1.0, 1.0).vorticity();
        VelocityPotential::new(n, n, 1.0, 1.0).velocity();
        VelocityPotential::new(n, n, 1.0, 1.0).laplacian();
        LidDrivenCavity::new(n, 100.0, 1.0).primary_vortex();
    }
    let v = PointVortex::with_core(0.0, 0.0, 1.0, 0.0);
    assert_eq!(v.velocity_at(0.0, 0.0), (0.0, 0.0));
}
