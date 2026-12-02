function ops = updateDiffusionOperator(ops,grid,cfg)
%UPDATEDIFFUSIONOPERATOR Central-difference viscous flux operator.

Nc = grid.Nc;
f = grid.internal;
D = cfg.physics.mu*f.A./f.d;
I = [f.P;f.P;f.N;f.N];
J = [f.P;f.N;f.P;f.N];
V = [D;-D;-D;D];
A = sparse(I,J,V,Nc,Nc);

bU = zeros(Nc,1);
bV = zeros(Nc,1);

% No-slip cylinder boundary: u=v=0.
Dw = cfg.physics.mu*grid.inner.A/grid.inner.d;
A = A+sparse(grid.inner.P,grid.inner.P,Dw,Nc,Nc);

% Prescribed velocity only on the inflow part of the far boundary.
mask = grid.outer.isInflow;
P = grid.outer.P(mask);
Do = cfg.physics.mu*grid.outer.A(mask)/grid.outer.d;
A = A+sparse(P,P,Do,Nc,Nc);
bU(P)=bU(P)+Do*cfg.physics.Uinf;

ops.Adiff = A;
ops.bDiffU = bU;
ops.bDiffV = bV;
ops.diffDiag = diag(A);
end
