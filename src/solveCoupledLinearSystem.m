function [x,info] = solveCoupledLinearSystem(A,b,x0,cfg)
%SOLVECOUPLEDLINEARSYSTEM GMRES/ILUTP solution of the monolithic block system.

info.usedDirect=false;
try
    setup.type='ilutp';
    setup.droptol=cfg.linear.iluDropTol;
    setup.udiag=1;
    [L,U]=ilu(A,setup);
    [x,flag,relres,iter,resvec]=gmres(A,b,cfg.linear.restart, ...
        cfg.linear.tol,cfg.linear.maxOuter,L,U,x0);
catch caught
    warning('ILU/GMRES setup failed: %s',caught.message);
    flag=99; relres=inf; iter=[0 0]; resvec=[];
    x=x0;
end

if flag~=0 && size(A,1)<=cfg.linear.fallbackDirectMaximum
    warning('GMRES flag=%d; applying sparse direct fallback.',flag);
    x=A\b;
    flag=0;
    relres=norm(A*x-b)/max(norm(b),eps);
    iter=[0 1];
    resvec=relres;
    info.usedDirect=true;
end

info.flag=flag;
info.relativeResidual=relres;
info.iteration=iter;
info.residualVector=resvec;
end
