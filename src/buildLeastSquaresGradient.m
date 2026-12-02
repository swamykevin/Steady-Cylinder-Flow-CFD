function op = buildLeastSquaresGradient(grid,bc)
%BUILDLEASTSQUARESGRADIENT Weighted least-squares cell gradient operator.
%
% Returns sparse operators such that
%     dqdx = op.Gx*q + op.cx
%     dqdy = op.Gy*q + op.cy
%
% bc.innerType and bc.outerType use 0 for zero-Neumann and 1 for
% Dirichlet. Values may be scalars or Ntheta-vectors.

Nr = grid.Nr; Nt = grid.Nt; Nc = grid.Nc;
innerType = expandBoundary(bc.innerType,Nt);
outerType = expandBoundary(bc.outerType,Nt);
innerValue = expandBoundary(bc.innerValue,Nt);
outerValue = expandBoundary(bc.outerValue,Nt);

% Repeated centre-cell coefficients are intentionally allowed and are
% summed automatically by sparse(). At most eight raw terms occur per row.
Ix = zeros(8*Nc,1); Jx = zeros(8*Nc,1); Vx = zeros(8*Nc,1);
Iy = zeros(8*Nc,1); Jy = zeros(8*Nc,1); Vy = zeros(8*Nc,1);
cx = zeros(Nc,1); cy = zeros(Nc,1);
pos = 0;

for j = 1:Nt
    jm = mod(j-2,Nt)+1;
    jp = mod(j,Nt)+1;
    for i = 1:Nr
        P = sub2ind([Nr Nt],i,j);
        xP = grid.X(P); yP = grid.Y(P);
        M = zeros(2,2);
        ids = zeros(8,1);
        raw = zeros(2,8);
        nTerm = 0;
        cRaw = zeros(2,1);

        % Two periodic angular neighbours.
        neighbourIds = [sub2ind([Nr Nt],i,jm),sub2ind([Nr Nt],i,jp)];
        for kk = 1:2
            Q = neighbourIds(kk);
            d = [grid.X(Q)-xP;grid.Y(Q)-yP];
            w = 1/max(dot(d,d),eps);
            a = w*d;
            M = M+w*(d*d');
            nTerm=nTerm+1; ids(nTerm)=Q; raw(:,nTerm)=raw(:,nTerm)+a;
            nTerm=nTerm+1; ids(nTerm)=P; raw(:,nTerm)=raw(:,nTerm)-a;
        end

        % Radial neighbours or boundary observations.
        if i > 1
            Q = sub2ind([Nr Nt],i-1,j);
            [M,ids,raw,nTerm] = addNeighbour(M,ids,raw,nTerm,P,Q,xP,yP,grid);
        else
            xb = grid.rf(1)*cos(grid.thetaC(j));
            yb = grid.rf(1)*sin(grid.thetaC(j));
            [M,ids,raw,nTerm,cRaw] = addBoundary(M,ids,raw,nTerm,cRaw, ...
                P,xP,yP,xb,yb,innerType(j),innerValue(j));
        end

        if i < Nr
            Q = sub2ind([Nr Nt],i+1,j);
            [M,ids,raw,nTerm] = addNeighbour(M,ids,raw,nTerm,P,Q,xP,yP,grid);
        else
            xb = grid.rf(end)*cos(grid.thetaC(j));
            yb = grid.rf(end)*sin(grid.thetaC(j));
            [M,ids,raw,nTerm,cRaw] = addBoundary(M,ids,raw,nTerm,cRaw, ...
                P,xP,yP,xb,yb,outerType(j),outerValue(j));
        end

        coeff = M\raw(:,1:nTerm);
        cxy = M\cRaw;
        cx(P)=cxy(1); cy(P)=cxy(2);
        for kk=1:nTerm
            pos=pos+1;
            Ix(pos)=P; Jx(pos)=ids(kk); Vx(pos)=coeff(1,kk);
            Iy(pos)=P; Jy(pos)=ids(kk); Vy(pos)=coeff(2,kk);
        end
    end
end

Ix=Ix(1:pos); Jx=Jx(1:pos); Vx=Vx(1:pos);
Iy=Iy(1:pos); Jy=Jy(1:pos); Vy=Vy(1:pos);
op.Gx = sparse(Ix,Jx,Vx,Nc,Nc);
op.Gy = sparse(Iy,Jy,Vy,Nc,Nc);
op.cx = cx;
op.cy = cy;
end

function [M,ids,raw,nTerm] = addNeighbour(M,ids,raw,nTerm,P,Q,xP,yP,grid)
d = [grid.X(Q)-xP;grid.Y(Q)-yP];
w = 1/max(dot(d,d),eps);
a = w*d;
M = M+w*(d*d');
nTerm=nTerm+1; ids(nTerm)=Q; raw(:,nTerm)=raw(:,nTerm)+a;
nTerm=nTerm+1; ids(nTerm)=P; raw(:,nTerm)=raw(:,nTerm)-a;
end

function [M,ids,raw,nTerm,cRaw] = addBoundary(M,ids,raw,nTerm,cRaw, ...
    P,xP,yP,xb,yb,type,value)
d = [xb-xP;yb-yP];
w = 1/max(dot(d,d),eps);
a = w*d;
M = M+w*(d*d');
if type == 1
    % q_b-q_P enters the least-squares right-hand side.
    nTerm=nTerm+1; ids(nTerm)=P; raw(:,nTerm)=raw(:,nTerm)-a;
    cRaw = cRaw+a*value;
end
% A zero-Neumann observation contributes to M but has zero right-hand side.
end

function out = expandBoundary(value,N)
if isscalar(value)
    out = repmat(value,N,1);
else
    out = value(:);
    if numel(out) ~= N
        error('Boundary array must contain Ntheta entries.');
    end
end
end
