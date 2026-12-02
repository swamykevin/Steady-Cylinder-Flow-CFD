function result = postProcessCylinder(state,potential,grid,ops,cfg)
%POSTPROCESSCYLINDER Produce normalized fields and final diagnostics.

U=cfg.physics.Uinf;
D=cfg.physics.D;
rho=cfg.physics.rho;
pInf=cfg.physics.pInf;

duDy=ops.u.Gy*state.u+ops.u.cy;
dvDx=ops.v.Gx*state.v+ops.v.cx;
omegaZ=dvDx-duDy;

result.u=reshape(state.u,grid.Nr,grid.Nt);
result.v=reshape(state.v,grid.Nr,grid.Nt);
result.p=reshape(state.p,grid.Nr,grid.Nt);
result.uOverUinf=result.u/U;
result.vOverUinf=result.v/U;
result.Cp=(result.p-pInf)/(0.5*rho*U^2);
result.omegaDOverU=reshape(omegaZ*D/U,grid.Nr,grid.Nt);
result.phiPotential=reshape(potential.phi,grid.Nr,grid.Nt);
result.uPotential=reshape(potential.u/U,grid.Nr,grid.Nt);
result.vPotential=reshape(potential.v/U,grid.Nr,grid.Nt);
result.forceCoefficients=computeForceCoefficients(state,grid,cfg);

[result.finalResidual,result.residualFields]= ...
    evaluateResiduals(state,grid,ops,cfg);
end
