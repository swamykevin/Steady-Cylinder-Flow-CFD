function [state,residual] = solvePotentialFlow(grid,cfg,opPhi)
%SOLVEPOTENTIALFLOW Cell-centred FVM solution of Laplace's equation.
%
% Cylinder: zero normal velocity (homogeneous Neumann condition).
% Far field: phi = Uinf*x (Dirichlet condition).

Nc = grid.Nc;
f  = grid.internal;
P=f.P; N=f.N;
g = f.A./f.d;

I = [P;P;N;N];
J = [P;N;P;N];
V = [g;-g;-g;g];
A = sparse(I,J,V,Nc,Nc);
b = zeros(Nc,1);

% Outer Dirichlet contribution. The inner boundary has zero flux.
go = grid.outer.A/grid.outer.d;
phiB = cfg.physics.Uinf*cfg.physics.Rout*cos(grid.thetaC(:));
Po = grid.outer.P;
A = A+sparse(Po,Po,go,Nc,Nc);
b(Po) = b(Po)+go.*phiB;

M = spdiags(max(diag(A),eps),0,Nc,Nc);
[phi,flag,~,~,resvec] = pcg(A,b,cfg.potential.tol, ...
    cfg.potential.maxIter,M);

if flag ~= 0
    warning('Potential PCG flag=%d; using sparse direct fallback.',flag);
    phi = A\b;
    resvec(end+1,1)=norm(A*phi-b,2);
end

u = opPhi.Gx*phi+opPhi.cx;
v = opPhi.Gy*phi+opPhi.cy;
speed2 = u.^2+v.^2;
p = cfg.physics.pInf+0.5*cfg.physics.rho* ...
    (cfg.physics.Uinf^2-speed2);

state.phi = phi;
state.u = u;
state.v = v;
state.p = p;
state.p = state.p-mean(state.p(grid.outer.P(grid.outer.isOutflow)));

residual.absolute = resvec(:);
residual.relative = resvec(:)/max(resvec(1),eps);
residual.finalEquationNorm = norm(A*phi-b,2)/max(norm(b,2),eps);
end
