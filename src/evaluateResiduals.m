function [res,details] = evaluateResiduals(state,grid,ops,cfg)
%EVALUATERESIDUALS Evaluate the converged QUICK/CDS steady equations.

Nc=grid.Nc;
f=grid.internal;
P=f.P; N=f.N;
rho=cfg.physics.rho;
mu=cfg.physics.mu;
U=cfg.physics.Uinf;
Dref=cfg.physics.D;

flux=computeMassFluxes(state,grid,ops,cfg);
F=flux.Fint;
outerU=U*ones(grid.Nt,1);
outerV=zeros(grid.Nt,1);
[uQ,~]=quickFaceValues(state.u,F,grid,0,outerU, ...
                       cfg.numerics.boundedQUICK);
[vQ,~]=quickFaceValues(state.v,F,grid,0,outerV, ...
                       cfg.numerics.boundedQUICK);

Dface=mu*f.A./f.d;
fluxU=F.*uQ-Dface.*(state.u(N)-state.u(P));
fluxV=F.*vQ-Dface.*(state.v(N)-state.v(P));
momU=accumarray(P,fluxU,[Nc 1])-accumarray(N,fluxU,[Nc 1]);
momV=accumarray(P,fluxV,[Nc 1])-accumarray(N,fluxV,[Nc 1]);
mass=accumarray(P,F,[Nc 1])-accumarray(N,F,[Nc 1]);

% No-slip cylinder diffusion.
Pw=grid.inner.P;
Dw=mu*grid.inner.A/grid.inner.d;
momU=momU+accumarray(Pw,Dw.*state.u(Pw),[Nc 1]);
momV=momV+accumarray(Pw,Dw.*state.v(Pw),[Nc 1]);

% Far-field fluxes.
Po=grid.outer.P;
Fo=flux.Fouter;
in=grid.outer.isInflow;
out=grid.outer.isOutflow;
Do=mu*grid.outer.A/grid.outer.d;
momU=momU+accumarray(Po(in), ...
    Fo(in)*U+Do(in).*(state.u(Po(in))-U),[Nc 1]);
momV=momV+accumarray(Po(in), ...
    Do(in).*state.v(Po(in)),[Nc 1]);

qU=state.u(Po);
qV=state.v(Po);
back=out & Fo<0;
qU(back)=U;
qV(back)=0;
momU=momU+accumarray(Po(out),Fo(out).*qU(out),[Nc 1]);
momV=momV+accumarray(Po(out),Fo(out).*qV(out),[Nc 1]);
mass=mass+accumarray(Po,Fo,[Nc 1]);

% Least-squares pressure gradient.
momU=momU+grid.volume.*(ops.p.Gx*state.p+ops.p.cx);
momV=momV+grid.volume.*(ops.p.Gy*state.p+ops.p.cy);

% Differential-equation residuals, nondimensionalized by reference scales.
Ru=(momU./grid.volume)/(rho*U^2/Dref);
Rv=(momV./grid.volume)/(rho*U^2/Dref);
Rc=(mass./grid.volume)/(rho*U/Dref);

res.xMomentum=sqrt(mean(Ru.^2));
res.yMomentum=sqrt(mean(Rv.^2));
res.continuity=sqrt(mean(Rc.^2));
res.combined=max([res.xMomentum,res.yMomentum,res.continuity]);

details.Ru=Ru;
details.Rv=Rv;
details.Rc=Rc;
details.flux=flux;
details.netMass=sum(Fo);
details.massImbalance=abs(sum(Fo))/(rho*U*Dref);
end
