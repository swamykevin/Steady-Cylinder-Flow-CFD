function force = computeForceCoefficients(state,grid,cfg)
%COMPUTEFORCECOEFFICIENTS Integrate cylinder pressure and wall-shear forces.
%
% Forces are per unit span. Wall pressure and wall shear are reconstructed
% from the first two radial cell layers. Pressure uses the solver's
% zero-normal-gradient wall condition, while velocity uses the no-slip value.

P = grid.inner.P;
j = (1:grid.Nt)';
P2 = sub2ind([grid.Nr grid.Nt],2*ones(grid.Nt,1),j);
theta = grid.thetaC(:);
ct = cos(theta);
st = sin(theta);
ds = grid.inner.A;

rho = cfg.physics.rho;
U = cfg.physics.Uinf;
D = cfg.physics.D;
mu = cfg.physics.mu;

% Nonuniform quadratic wall reconstruction with dp/dn=0.
x1 = grid.rc(1)-cfg.physics.Rcyl;
x2 = grid.rc(2)-cfg.physics.Rcyl;
pWall = state.p(P)-(state.p(P2)-state.p(P))*x1^2/(x2^2-x1^2);
pWall = pWall-cfg.physics.pInf;

% Pressure force: -p*n, where n points from the cylinder into the fluid.
FxPressure = sum(-pWall.*ct.*ds);
FyPressure = sum(-pWall.*st.*ds);

% Quadratic no-slip wall derivative on the nonuniform radial grid.
% e_theta = (-sin(theta), cos(theta)).
uTangential1 = -st.*state.u(P)+ct.*state.v(P);
uTangential2 = -st.*state.u(P2)+ct.*state.v(P2);
c1 = x2/(x1*(x2-x1));
c2 = -x1/(x2*(x2-x1));
dTangentialDn = c1*uTangential1+c2*uTangential2;
tauTangential = mu*dTangentialDn;
FxViscous = sum(tauTangential.*(-st).*ds);
FyViscous = sum(tauTangential.*ct.*ds);

qRef = 0.5*rho*U^2*D;
force.CdPressure = FxPressure/qRef;
force.CdViscous = FxViscous/qRef;
force.ClPressure = FyPressure/qRef;
force.ClViscous = FyViscous/qRef;
force.Cd = force.CdPressure+force.CdViscous;
force.Cl = force.ClPressure+force.ClViscous;
force.Fx = FxPressure+FxViscous;
force.Fy = FyPressure+FyViscous;
end
