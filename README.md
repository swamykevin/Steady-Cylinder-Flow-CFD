# Steady 2-D incompressible flow around a circular cylinder

This MATLAB package solves the **steady incompressible Navier–Stokes equations** around a circular cylinder on a body-fitted O-grid. It is a laminar, direct discretization of the governing equations: no turbulence model is used.

The requested case is built in:

| Quantity | Value |
|---|---:|
| Cylinder diameter, `D` | 1 m |
| Outer radius, `Rout` | 25D |
| Reynolds number, `Re_D` | 200 |
| Density, `rho` | 1 kg/m³ |
| Free-stream speed, `Uinf` | 1 m/s |
| Dynamic viscosity, `mu=rho*Uinf*D/Re_D` | 0.005 Pa·s |

## Live Interactive Simulation

[Launch Live Cylinder Flow Simulation](https://swamykevin.github.io/Steady-Cylinder-Flow-CFD/)

Explore numerical potential flow around a circular cylinder, including interactive O-grid generation, velocity contours, pressure coefficients, streamlines and grid sensitivity.

The application also supports visualization of viscous Navier-Stokes results exported from the original MATLAB solver.

## Important physical interpretation

Two-dimensional cylinder flow at `Re_D=200` is intrinsically unsteady and develops periodic vortex shedding. A strictly steady computation therefore does **not** give the physical statistically periodic DNS solution. This package solves the full 360-degree O-grid without axisymmetry or reflection-symmetry projection and directly seeks a steady solution at `Re_D=200`.

For physical vortex shedding, Strouhal number and time-averaged loads, the equations must be advanced in real physical time. Adding that capability would be a different solver and is intentionally not disguised here as a steady calculation.

## Numerical formulation

| Component | Implementation |
|---|---|
| Grid | Cell-centred orthogonal O-grid, exponentially clustered at the cylinder |
| Initialization | Numerical FVM solution of `div(grad(phi))=0`, followed by `u=grad(phi)` and Bernoulli pressure |
| Governing variables | Collocated Cartesian `u`, `v`, and `p` |
| Pressure–velocity coupling | Monolithic sparse block system with Rhie–Chow face interpolation |
| Convection | Bounded QUICK, implemented as deferred correction about an implicit upwind operator |
| Diffusion | Second-order central normal differencing |
| Cell gradients | Weighted least-squares, cell-based |
| Nonlinearity | Algebraic Picard iterations with line relaxation directly at `Re_D=200` |
| Time treatment | None—no transient term and no pseudo-time formulation |
| Far field | Prescribed velocity/zero pressure-gradient on inflow arc; zero velocity-gradient/prescribed pressure on outflow arc |
| Cylinder | No penetration and no slip |

At nonlinear convergence, the deferred correction is the full bounded QUICK face flux. The upwind operator supplies only the implicit linearization.

### Lift and drag

Pressure and viscous wall tractions are integrated over every cylinder face after each coupled nonlinear iteration:

```text
Cd = Fx/(0.5*rho*Uinf^2*D)
Cl = Fy/(0.5*rho*Uinf^2*D)
```

The saved `nsHistory` structure contains `Cd`, `Cl`, `CdPressure` and `CdViscous` against the global coupled iteration number. No symmetry projection is imposed. A physical unsteady calculation would produce an oscillating lift coefficient; this steady solver does not resolve that time history.

### Convergence test

A Reynolds-number stage is declared converged only when both conditions hold:

```text
max(R_x-momentum, R_y-momentum, R_continuity)       <= 1e-5
max(abs(R_previous(component)-R_current(component))) <= 1e-5
```

The second quantity is saved as `nsHistory.residualChange` and included in the residual plot.

## Run

Open MATLAB in this folder and run:

```matlab
run_cylinder_dns
```

The default `reference` grid is `64 x 256`. For a quick installation check:

```matlab
run_self_test
run('examples/run_demo.m')
```

Available grid presets are selected near the top of `run_cylinder_dns.m`:

```matlab
cfg = defaultConfig('demo');       % 24 x 72; smoke test only
cfg = defaultConfig('reference');  % 64 x 256
cfg = defaultConfig('fine');       % 128 x 512
```

The main driver plots:

- Complete and near-wall O-grid views
- Laplace-equation initialization residual
- Laplace-potential contour, `phi/(Uinf*D)`
- x-momentum, y-momentum and continuity residuals
- `Cd` and `Cl` versus coupled nonlinear iteration
- `u/Uinf`
- `v/Uinf`
- `Cp=(p-pInf)/(0.5*rho*Uinf^2)`
- `omega_z*D/Uinf`

It saves the numerical fields to `results/cylinder_Re200_solution.mat`. Figures are not exported automatically.

## Project structure

```text
CylinderDNS_FVM/
├── CITATION.cff
├── run_cylinder_dns.m
├── run_self_test.m
├── examples/
│   └── run_demo.m
├── src/
│   ├── assembleCoupledSystem.m
│   ├── buildLeastSquaresGradient.m
│   ├── buildOperators.m
│   ├── computeMassFluxes.m
│   ├── computeForceCoefficients.m
│   ├── defaultConfig.m
│   ├── evaluateResiduals.m
│   ├── generateOGrid.m
│   ├── plotCylinderResults.m
│   ├── plotLaplacePotential.m
│   ├── plotOGrid.m
│   ├── postProcessCylinder.m
│   ├── quickFaceValues.m
│   ├── solveCoupledLinearSystem.m
│   ├── solvePotentialFlow.m
│   ├── solveSteadyCoupled.m
│   └── updateDiffusionOperator.m
└── results/
```

## Verification required before reporting results

The included grids are presets, not proof of grid independence. Before treating a result as DNS-quality:

1. Compare at least the `reference` and `fine` grids, preferably with an intermediate grid.
2. Monitor drag, separation angle, wake length and surface-pressure distribution—not only contour appearance.
3. Tighten the nonlinear and linear tolerances and demonstrate that integral quantities do not change.
4. Increase `Rout` to check far-field independence.
5. Compare the steady base flow only with published steady-base-flow data. Do not compare it to time-averaged unsteady data as though they were the same solution.

## Main references

- B. P. Leonard, “A stable and accurate convective modelling procedure based on quadratic upstream interpolation,” *Computer Methods in Applied Mechanics and Engineering*, 19, 59–98, 1979.
- C. M. Rhie and W. L. Chow, “Numerical study of the turbulent flow past an airfoil with trailing edge separation,” *AIAA Journal*, 21(11), 1525–1532, 1983.
- F. Moukalled, L. Mangani and M. Darwish, *The Finite Volume Method in Computational Fluid Dynamics*, Springer, 2016.
- J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.

## License

MIT License. See `LICENSE`.
