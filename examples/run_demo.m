%% Fast demonstration run
% Copy the main driver workflow but use a deliberately coarse grid. This is
% for installation testing only and must not be used for quantitative DNS.

clear; clc; close all;
exampleRoot=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(exampleRoot,'src'));
cfg=defaultConfig('demo');
cfg.solver.maxNonlinearIter=80;
cfg.output.saveMat=false;

grid=generateOGrid(cfg);
ops=buildOperators(grid,cfg);
[potential,laplaceHistory]=solvePotentialFlow(grid,cfg,ops.phi);
[state,nsHistory,cfg]=solveSteadyCoupled(potential,grid,ops,cfg);
ops=updateDiffusionOperator(ops,grid,cfg);
result=postProcessCylinder(state,potential,grid,ops,cfg);
plotCylinderResults(result,laplaceHistory,nsHistory,grid,cfg);
