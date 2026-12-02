function ops = buildOperators(grid,cfg)
%BUILDOPERATORS Precompute gradient, topology and diffusion operators.

Nt = grid.Nt;
inflow = grid.outer.isInflow;
outflow = grid.outer.isOutflow;

% Potential: slip cylinder, prescribed uniform-flow potential outside.
bc.innerType = 0;
bc.innerValue = 0;
bc.outerType = ones(Nt,1);
bc.outerValue = cfg.physics.Uinf*cfg.physics.Rout*cos(grid.thetaC(:));
ops.phi = buildLeastSquaresGradient(grid,bc);

% u: no-slip wall, prescribed inflow, zero-gradient outflow.
bc.innerType = 1;
bc.innerValue = 0;
bc.outerType = double(inflow);
bc.outerValue = cfg.physics.Uinf*double(inflow);
ops.u = buildLeastSquaresGradient(grid,bc);

% v: no-slip wall, zero prescribed inflow, zero-gradient outflow.
bc.innerType = 1;
bc.innerValue = 0;
bc.outerType = double(inflow);
bc.outerValue = zeros(Nt,1);
ops.v = buildLeastSquaresGradient(grid,bc);

% p: zero-normal-gradient at wall/inflow; p=pInf at outflow.
bc.innerType = 0;
bc.innerValue = 0;
bc.outerType = double(outflow);
bc.outerValue = cfg.physics.pInf*double(outflow);
ops.p = buildLeastSquaresGradient(grid,bc);

f = grid.internal;
nf = f.count;
rows = (1:nf)';
wN = 1-f.wP;
ops.H = sparse(rows,f.P,f.wP,nf,grid.Nc)+ ...
        sparse(rows,f.N,wN,nf,grid.Nc);
ops.Dp = sparse(rows,f.N,1./f.d,nf,grid.Nc)+ ...
         sparse(rows,f.P,-1./f.d,nf,grid.Nc);
ops.B = sparse([f.P;f.N],[rows;rows], ...
               [ones(nf,1);-ones(nf,1)],grid.Nc,nf);

ops = updateDiffusionOperator(ops,grid,cfg);
end
