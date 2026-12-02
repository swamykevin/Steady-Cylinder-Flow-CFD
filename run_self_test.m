function run_self_test
%RUN_SELF_TEST Lightweight geometry, Laplace and assembly checks.

root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'));
cfg=defaultConfig('demo');
cfg.grid.Nr=8;
cfg.grid.Ntheta=24;
cfg.potential.tol=1e-11;
assert(cfg.solver.nonlinearTol==1e-5, ...
    'The nonlinear residual tolerance must be 1e-5.');
assert(cfg.solver.residualChangeTol==1e-5, ...
    'The residual-change tolerance must be 1e-5.');
grid=generateOGrid(cfg);
ops=buildOperators(grid,cfg);

assert(abs(grid.rf(1)-0.5)<1e-14,'Incorrect cylinder radius.');
assert(abs(grid.rf(end)-25)<1e-14,'Incorrect outer radius.');
assert(all(grid.volume>0),'Non-positive control-volume area.');
assert(max(abs(sum(ops.B,1)))<1e-14,'Internal face incidence is not conservative.');

[potential,laplace]=solvePotentialFlow(grid,cfg,ops.phi);
assert(all(isfinite([potential.u;potential.v;potential.p])),'Non-finite initializer.');
assert(laplace.finalEquationNorm<1e-7,'Laplace equation did not converge.');

uniformState.u=zeros(grid.Nc,1);
uniformState.v=zeros(grid.Nc,1);
uniformState.p=3.0*ones(grid.Nc,1);
uniformForce=computeForceCoefficients(uniformState,grid,cfg);
assert(abs(uniformForce.Cd)<1e-12 && abs(uniformForce.Cl)<1e-12, ...
    'Uniform pressure produced a non-zero cylinder force.');

[A,b]=assembleCoupledSystem(potential,grid,ops,cfg);
assert(all(size(A)==[3*grid.Nc 3*grid.Nc]),'Wrong coupled matrix size.');
assert(numel(b)==3*grid.Nc,'Wrong coupled right-hand-side size.');
assert(all(isfinite(nonzeros(A))) && all(isfinite(b)),'Non-finite matrix entry.');

fprintf('All cylinder-solver self-tests passed.\n');
end
