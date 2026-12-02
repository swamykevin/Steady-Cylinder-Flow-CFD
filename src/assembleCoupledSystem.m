function [A,b,flux] = assembleCoupledSystem(state,grid,ops,cfg)
%ASSEMBLECOUPLEDSYSTEM Assemble one monolithic [u,v,p] Picard system.
%
% Convection is implicit first-order upwind plus an explicit deferred QUICK
% correction. Thus the converged discrete equation contains QUICK, while
% retaining a well-conditioned transport operator during nonlinear solves.

Nc=grid.Nc;
f=grid.internal;
P=f.P; N=f.N;
rho=cfg.physics.rho;

flux=computeMassFluxes(state,grid,ops,cfg);
F=flux.Fint;

% Implicit upwind convection matrix.
positive=F>=0;
negative=~positive;
I=[P(positive);N(positive);P(negative);N(negative)];
J=[P(positive);P(positive);N(negative);N(negative)];
V=[F(positive);-F(positive);F(negative);-F(negative)];
Aconv=sparse(I,J,V,Nc,Nc);

% Far-field outflow is implicit when the mass flux leaves the domain.
Po=grid.outer.P;
Fo=flux.Fouter;
outLeaving=grid.outer.isOutflow & Fo>=0;
Aconv=Aconv+sparse(Po(outLeaving),Po(outLeaving),Fo(outLeaving),Nc,Nc);

Aq=ops.Adiff+Aconv;
bU=ops.bDiffU;
bV=ops.bDiffV;

% Deferred QUICK correction on every internal face.
outerU=cfg.physics.Uinf*ones(grid.Nt,1);
outerV=zeros(grid.Nt,1);
[uQ,uUp]=quickFaceValues(state.u,F,grid,0,outerU, ...
                         cfg.numerics.boundedQUICK);
[vQ,vUp]=quickFaceValues(state.v,F,grid,0,outerV, ...
                         cfg.numerics.boundedQUICK);
Cu=F.*(uQ-uUp);
Cv=F.*(vQ-vUp);
bU=bU+accumarray(P,-Cu,[Nc 1])+accumarray(N,Cu,[Nc 1]);
bV=bV+accumarray(P,-Cv,[Nc 1])+accumarray(N,Cv,[Nc 1]);

% Prescribed boundary convection: inflow and any detected outflow backflow.
prescribed=grid.outer.isInflow | (grid.outer.isOutflow & Fo<0);
bU=bU+accumarray(Po(prescribed),-Fo(prescribed)*cfg.physics.Uinf,[Nc 1]);
% v boundary value is zero, so it makes no contribution to bV.

% Least-squares cell-based pressure gradient in both momentum equations.
Vcell=spdiags(grid.volume,0,Nc,Nc);
ApX=Vcell*ops.p.Gx;
ApY=Vcell*ops.p.Gy;
bU=bU-grid.volume.*ops.p.cx;
bV=bV-grid.volume.*ops.p.cy;

[CmatU,CmatV,CmatP,bC]=continuityBlocks(flux,grid,ops,cfg);

% Algebraic row scaling only; it introduces no pseudo-time term.
momScale=max(abs(diag(Aq)),1.0e-12);
Sm=spdiags(1./momScale,0,Nc,Nc);
contScale=max(rho*cfg.physics.Uinf*grid.perimeter,1.0e-12);
Sc=spdiags(1./contScale,0,Nc,Nc);

Z=sparse(Nc,Nc);
A=[Sm*Aq, Z,       Sm*ApX; ...
   Z,       Sm*Aq, Sm*ApY; ...
   Sc*CmatU,Sc*CmatV,Sc*CmatP];
b=[Sm*bU;Sm*bV;Sc*bC];
end

function [Cu,Cv,Cp,b] = continuityBlocks(flux,grid,ops,cfg)
Nc=grid.Nc;
f=grid.internal;
nf=f.count;
rho=cfg.physics.rho;

H=ops.H;
Fu=spdiags(rho*f.A.*f.nx,0,nf,nf)*H;
Fv=spdiags(rho*f.A.*f.ny,0,nf,nf)*H;
Gnormal=spdiags(f.nx,0,nf,nf)*(H*ops.p.Gx)+ ...
        spdiags(f.ny,0,nf,nf)*(H*ops.p.Gy);
Fp=-spdiags(rho*f.A.*flux.df,0,nf,nf)*(ops.Dp-Gnormal);

Cu=ops.B*Fu;
Cv=ops.B*Fv;
Cp=ops.B*Fp;
b=zeros(Nc,1);

% Prescribed inflow flux is a continuity-equation constant.
in=grid.outer.isInflow;
Po=grid.outer.P;
Ffixed=rho*grid.outer.A(in).*cfg.physics.Uinf.*grid.outer.nx(in);
b=b-accumarray(Po(in),Ffixed,[Nc 1]);

% Outflow velocity and pressure remain coupled through Rhie-Chow.
out=grid.outer.isOutflow;
Pout=Po(out);
no=numel(Pout);
if no>0
    row=(1:no)';
    S=sparse(row,Pout,ones(no,1),no,Nc);
    Ao=grid.outer.A(out);
    nx=grid.outer.nx(out);
    ny=grid.outer.ny(out);
    df=flux.dfOuter(out);
    Cu=Cu+S'*spdiags(rho*Ao.*nx,0,no,no)*S;
    Cv=Cv+S'*spdiags(rho*Ao.*ny,0,no,no)*S;
    Qp=sparse(row,Pout,repmat(1/grid.outer.d,no,1),no,Nc)+ ...
       spdiags(nx,0,no,no)*(S*ops.p.Gx)+ ...
       spdiags(ny,0,no,no)*(S*ops.p.Gy);
    Cp=Cp+S'*spdiags(rho*Ao.*df,0,no,no)*Qp;
    pressureConstant=-rho*Ao.*df*cfg.physics.pInf/grid.outer.d;
    b=b-S'*pressureConstant;
end
end
