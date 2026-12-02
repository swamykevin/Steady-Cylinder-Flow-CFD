%% Steady 2-D incompressible cylinder-flow solver
% Cell-centred O-grid FVM with potential-flow hybrid initialization,
% QUICK convection, central diffusion, least-squares cell gradients and a
% monolithic pressure-velocity coupled solve. No pseudo-time term is used.

clear; clc; close all;
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'));

% Choose 'coarse', 'mid', or 'fine'. A credible reported result must be
% supported by a grid-independence study using at least two finer grids.
cfg=defaultConfig('mid');

fprintf('Generating %d x %d O-grid (Rout/D = %.1f)...\n', ...
    cfg.grid.Nr,cfg.grid.Ntheta,cfg.physics.Rout/cfg.physics.D);
grid=generateOGrid(cfg);
ops=buildOperators(grid,cfg);
gridFigure=plotOGrid(grid,cfg); 

fprintf('Solving the potential-flow Laplace initializer...\n');
[potential,laplaceHistory]=solvePotentialFlow(grid,cfg,ops.phi);
fprintf('Laplace relative equation residual: %.3e\n', ...
    laplaceHistory.finalEquationNorm);
laplaceFigure=plotLaplacePotential(potential,grid,cfg);

% Plot the velocity and pressure fields produced by the potential-flow
% initializer before starting the viscous Navier--Stokes solve.
potentialFieldFigure=plotPotentialUVP(potential,grid,cfg);
drawnow;

fprintf('Starting the monolithic pressure-velocity coupled solve...\n');
[state,nsHistory,cfg]=solveSteadyCoupled(potential,grid,ops,cfg);
ops=updateDiffusionOperator(ops,grid,cfg);
result=postProcessCylinder(state,potential,grid,ops,cfg);

fprintf('\nFinal nondimensional RMS residuals:\n');
fprintf('  x-momentum : %.3e\n',result.finalResidual.xMomentum);
fprintf('  y-momentum : %.3e\n',result.finalResidual.yMomentum);
fprintf('  continuity : %.3e\n',result.finalResidual.continuity);
fprintf('  global mass imbalance: %.3e\n', ...
    result.residualFields.massImbalance);
fprintf('\nFinal cylinder force coefficients (per unit span):\n');
fprintf('  Cd total    : %.8f\n',result.forceCoefficients.Cd);
fprintf('    pressure  : %.8f\n',result.forceCoefficients.CdPressure);
fprintf('    viscous   : %.8f\n',result.forceCoefficients.CdViscous);
fprintf('  Cl total    : %+.8e\n',result.forceCoefficients.Cl);

figs=plotCylinderResults(result,laplaceHistory,nsHistory,grid,cfg); 

if cfg.output.saveMat
    outputFile=fullfile(root,cfg.output.fileName);
    outputDirectory=fileparts(outputFile);
    if ~exist(outputDirectory,'dir')
        mkdir(outputDirectory);
    end
    save(outputFile,'cfg','grid','potential','state','result', ...
         'laplaceHistory','nsHistory','-v7.3');
    fprintf('Saved numerical solution: %s\n',outputFile);
end

fprintf(['\nPhysical note: Re_D=200 cylinder flow is unsteady. This steady,\n' ...
         'full-domain calculation seeks a steady Navier--Stokes solution,\n' ...
         'not the time-periodic vortex-shedding solution.\n']);