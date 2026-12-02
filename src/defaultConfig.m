function cfg = defaultConfig(preset)
%DEFAULTCONFIG Configuration for the steady cylinder-flow FVM solver.
%
%   cfg = defaultConfig('coarse')       : fast smoke-test grid
%   cfg = defaultConfig('mid')          : normal working grid
%   cfg = defaultConfig('fine')         : grid-refinement candidate

% The solver is dimensional internally. With D = rho = Uinf = 1, the
% dimensional and usual cylinder-flow nondimensional variables coincide.

if nargin == 0
    preset = 'mid';
end

cfg.caseName       = 'steady_cylinder_Re200';
cfg.physics.D      = 1.0;       % cylinder diameter [m]
cfg.physics.Rcyl   = 0.5;       % cylinder radius [m]
cfg.physics.Rout   = 25.0;      % outer-domain radius [m] = 25D
cfg.physics.rho    = 1.0;       % density [kg/m^3]
cfg.physics.Uinf   = 1.0;       % free-stream speed [m/s]
cfg.physics.ReD    = 1000.0;     % Reynolds number based on D
cfg.physics.pInf   = 0.0;       % reference far-field pressure [Pa]
cfg.physics.mu     = cfg.physics.rho * cfg.physics.Uinf * ...
                     cfg.physics.D / cfg.physics.ReD;

switch lower(preset)
    case 'coarse'
        cfg.grid.Nr     = 70;
        cfg.grid.Ntheta = 90;
    case 'mid'
        cfg.grid.Nr     = 100;
        cfg.grid.Ntheta = 140;
    case 'fine'
        cfg.grid.Nr     = 130;
        cfg.grid.Ntheta = 180;
    otherwise
        error('Unknown preset "%s". Use coarse, mid, or fine.', preset);
end
cfg.grid.stretchBeta = 4.5;     % exponential radial clustering at the wall

% Potential-flow (Laplace) initialization.
cfg.potential.tol     = 1.0e-10;
cfg.potential.maxIter = 5000;

% Direct steady solution at the requested Reynolds number. No Reynolds
% continuation, transient term, or pseudo-time term is used by default.
cfg.solver.ReSequence       = cfg.physics.ReD;
cfg.solver.maxNonlinearIter = 250;
cfg.solver.nonlinearTol     = 1.0e-5;
cfg.solver.residualChangeTol = 1.0e-5;
cfg.solver.coupledRelax     = 0.55;
cfg.solver.minRelax         = 0.05;
cfg.solver.maxLineSearch    = 5;

% Fully coupled sparse linear solver.
cfg.linear.restart       = 60;
cfg.linear.maxOuter      = 8;
cfg.linear.tol           = 2.0e-7;
cfg.linear.iluDropTol    = 2.0e-3;
cfg.linear.fallbackDirectMaximum = 30000;

% QUICK is applied as a deferred correction about an implicit first-order
% upwind operator. At convergence, the retained convective face value is
% the QUICK value. Clipping makes it a bounded QUICK implementation.
cfg.numerics.boundedQUICK = true;
cfg.numerics.rhieChow     = true;

% Plot a useful near-wake window while retaining the complete R=25D grid.
cfg.plot.window = [-5 15 -7.5 7.5];
cfg.plot.levels = 80;
cfg.plot.colormap = turbo(256);

cfg.output.saveMat = true;
cfg.output.fileName = fullfile('results', 'cylinder_Re200_solution.mat');
end
