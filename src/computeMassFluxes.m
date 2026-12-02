function flux = computeMassFluxes(state,grid,ops,cfg)
%COMPUTEMASSFLUXES Collocated face fluxes with Rhie-Chow interpolation.

rho = cfg.physics.rho;
f = grid.internal;
P=f.P; N=f.N;
wP=f.wP; wN=1-wP;

gpX=ops.p.Gx*state.p+ops.p.cx;
gpY=ops.p.Gy*state.p+ops.p.cy;

uLin=wP.*state.u(P)+wN.*state.u(N);
vLin=wP.*state.v(P)+wN.*state.v(N);
un0=f.nx.*uLin+f.ny.*vLin;
F0=rho*f.A.*un0;

% Momentum diagonal estimate used only in Rhie-Chow interpolation.
aP=ops.diffDiag+ ...
   accumarray(P,max(F0,0),[grid.Nc 1])+ ...
   accumarray(N,max(-F0,0),[grid.Nc 1]);

Po=grid.outer.P;
uOuter=state.u(Po);
vOuter=state.v(Po);
uOuter(grid.outer.isInflow)=cfg.physics.Uinf;
vOuter(grid.outer.isInflow)=0;
Fouter0=rho*grid.outer.A.* ...
       (grid.outer.nx.*uOuter+grid.outer.ny.*vOuter);
out=grid.outer.isOutflow;
aP=aP+accumarray(Po(out),max(Fouter0(out),0),[grid.Nc 1]);
aP=max(aP,1.0e-12);

if cfg.numerics.rhieChow
    df=0.5*(grid.volume(P)./aP(P)+grid.volume(N)./aP(N));
    gradn=f.nx.*(wP.*gpX(P)+wN.*gpX(N))+ ...
          f.ny.*(wP.*gpY(P)+wN.*gpY(N));
    dpdn=(state.p(N)-state.p(P))./f.d;
    un=un0-df.*(dpdn-gradn);
else
    df=zeros(f.count,1);
    un=un0;
end
Fint=rho*f.A.*un;

Fouter=Fouter0;
dfOuter=zeros(grid.Nt,1);
if cfg.numerics.rhieChow
    dfOuter(out)=grid.volume(Po(out))./aP(Po(out));
    gradnOuter=grid.outer.nx.*gpX(Po)+grid.outer.ny.*gpY(Po);
    dpdnOuter=(cfg.physics.pInf-state.p(Po))/grid.outer.d;
    unOuter=state.u(Po).*grid.outer.nx+state.v(Po).*grid.outer.ny;
    unOuter(out)=unOuter(out)-dfOuter(out).* ...
        (dpdnOuter(out)-gradnOuter(out));
    unOuter(grid.outer.isInflow)=cfg.physics.Uinf* ...
        grid.outer.nx(grid.outer.isInflow);
    Fouter=rho*grid.outer.A.*unOuter;
end

flux.Fint=Fint;
flux.Fouter=Fouter;
flux.df=df;
flux.dfOuter=dfOuter;
flux.aP=aP;
flux.gpX=gpX;
flux.gpY=gpY;
end
