function grid = generateOGrid(cfg)
%GENERATEOGRID Construct a cell-centred, orthogonal O-grid.
%
% Radial faces are exponentially distributed so the smallest cells lie at
% the no-slip cylinder. Angular faces are uniformly spaced and periodic.

Nr = cfg.grid.Nr;
Nt = cfg.grid.Ntheta;
a  = cfg.physics.Rcyl;
R  = cfg.physics.Rout;
b  = cfg.grid.stretchBeta;

if Nr < 4 || Nt < 12 || mod(Nt,2) ~= 0
    error('Use Nr >= 4 and an even Ntheta >= 12.');
end

s = linspace(0,1,Nr+1)';
if abs(b) < eps
    rf = a + (R-a)*s;
else
    rf = a + (R-a)*(exp(b*s)-1)/(exp(b)-1);
end

dtheta = 2*pi/Nt;
thetaF = (0:Nt)*dtheta;
thetaC = ((0:Nt-1)+0.5)*dtheta;

% Exact area-centroid radius of an annular sector.
radialMoment = (2/3)*(rf(2:end).^3-rf(1:end-1).^3) ./ ...
                        (rf(2:end).^2-rf(1:end-1).^2);
angularCentroidFactor = sin(0.5*dtheta)/(0.5*dtheta);
rc = radialMoment*angularCentroidFactor;

[RC,TH] = ndgrid(rc,thetaC);
X = RC.*cos(TH);
Y = RC.*sin(TH);

annularArea = 0.5*(rf(2:end).^2-rf(1:end-1).^2)*dtheta;
volume = repmat(annularArea,1,Nt);

grid.Nr = Nr;
grid.Nt = Nt;
grid.Nc = Nr*Nt;
grid.rf = rf;
grid.rc = rc;
grid.thetaF = thetaF;
grid.thetaC = thetaC;
grid.dtheta = dtheta;
grid.X = X;
grid.Y = Y;
grid.volume = volume(:);
grid.dr = diff(rf);

% Cell perimeter, used only for robust algebraic row scaling.
perimeter = (rf(2:end)+rf(1:end-1))*dtheta + 2*diff(rf);
grid.perimeter = repmat(perimeter,1,Nt);
grid.perimeter = grid.perimeter(:);

grid = buildFaces(grid,cfg);

if any(grid.volume <= 0) || any(diff(grid.rf) <= 0)
    error('O-grid generation failed: non-positive cell size detected.');
end
end

function grid = buildFaces(grid,cfg)
Nr = grid.Nr;
Nt = grid.Nt;
dth = grid.dtheta;

% Internal radial faces: owner is the smaller-radius cell.
nRad = (Nr-1)*Nt;
Pr = zeros(nRad,1); NrCell = zeros(nRad,1);
Ar = zeros(nRad,1); nxr = zeros(nRad,1); nyr = zeros(nRad,1);
drPN = zeros(nRad,1); wrP = zeros(nRad,1);
secondPosR = zeros(nRad,1); secondNegR = zeros(nRad,1);
cPosR = zeros(nRad,3); cNegR = zeros(nRad,3);

k = 0;
for j = 1:Nt
    ct = cos(grid.thetaC(j));
    st = sin(grid.thetaC(j));
    for i = 1:Nr-1
        k = k+1;
        Pr(k) = sub2ind([Nr Nt],i,j);
        NrCell(k) = sub2ind([Nr Nt],i+1,j);
        rFace = grid.rf(i+1);
        Ar(k) = rFace*dth;
        nxr(k) = ct;
        nyr(k) = st;
        dP = rFace-grid.rc(i);
        dN = grid.rc(i+1)-rFace;
        drPN(k) = dP+dN;
        wrP(k) = dN/(dP+dN);

        if i > 1
            secondPosR(k) = sub2ind([Nr Nt],i-1,j);
            sW = grid.rc(i-1)-rFace;
        else
            secondPosR(k) = 0; % cylinder boundary value
            sW = grid.rf(1)-rFace;
        end
        if i+1 < Nr
            secondNegR(k) = sub2ind([Nr Nt],i+2,j);
            sE = grid.rc(i+2)-rFace;
        else
            secondNegR(k) = 0; % outer far-field value
            sE = grid.rf(end)-rFace;
        end

        sP = -dP; sN = dN;
        cPosR(k,:) = lagrangeAtZero([sW sP sN]);
        cNegR(k,:) = lagrangeAtZero([sP sN sE]);
    end
end

% Internal angular faces, including the periodic theta=2*pi seam.
nAng = Nr*Nt;
Pa = zeros(nAng,1); Na = zeros(nAng,1);
Aa = zeros(nAng,1); nxa = zeros(nAng,1); nya = zeros(nAng,1);
daPN = zeros(nAng,1); waP = 0.5*ones(nAng,1);
secondPosA = zeros(nAng,1); secondNegA = zeros(nAng,1);
cPosA = repmat([-1/8 6/8 3/8],nAng,1);
cNegA = repmat([ 3/8 6/8 -1/8],nAng,1);

k = 0;
for j = 1:Nt
    jp = mod(j,Nt)+1;
    jm = mod(j-2,Nt)+1;
    jpp = mod(j,Nt)+1;
    jpp = mod(jpp,Nt)+1;
    tf = grid.thetaF(j+1);
    etx = -sin(tf); ety = cos(tf);
    for i = 1:Nr
        k = k+1;
        Pa(k) = sub2ind([Nr Nt],i,j);
        Na(k) = sub2ind([Nr Nt],i,jp);
        secondPosA(k) = sub2ind([Nr Nt],i,jm);
        secondNegA(k) = sub2ind([Nr Nt],i,jpp);
        Aa(k) = grid.dr(i);
        nxa(k) = etx;
        nya(k) = ety;
        daPN(k) = 2*grid.rc(i)*sin(0.5*grid.dtheta);
    end
end

f.P = [Pr;Pa];
f.N = [NrCell;Na];
f.A = [Ar;Aa];
f.nx = [nxr;nxa];
f.ny = [nyr;nya];
f.d = [drPN;daPN];
f.wP = [wrP;waP];
f.secondPositive = [secondPosR;secondPosA];
f.secondNegative = [secondNegR;secondNegA];
f.cPositive = [cPosR;cPosA];
f.cNegative = [cNegR;cNegA];
f.isRadial = [true(nRad,1);false(nAng,1)];
f.count = nRad+nAng;
grid.internal = f;

% Cylinder and far-field boundary faces.
j = (1:Nt)';
Pinner = sub2ind([Nr Nt],ones(Nt,1),j);
Pouter = sub2ind([Nr Nt],Nr*ones(Nt,1),j);
ct = cos(grid.thetaC(:)); st = sin(grid.thetaC(:));

grid.inner.P  = Pinner;
grid.inner.A  = cfg.physics.Rcyl*dth*ones(Nt,1);
grid.inner.nx = -ct;
grid.inner.ny = -st;
grid.inner.d  = grid.rc(1)-cfg.physics.Rcyl;

grid.outer.P  = Pouter;
grid.outer.A  = cfg.physics.Rout*dth*ones(Nt,1);
grid.outer.nx = ct;
grid.outer.ny = st;
grid.outer.d  = cfg.physics.Rout-grid.rc(end);
grid.outer.isInflow = ct < 0;
grid.outer.isOutflow = ~grid.outer.isInflow;
end

function c = lagrangeAtZero(s)
% Coefficients of a quadratic through locations s, evaluated at zero.
c = zeros(1,3);
for a = 1:3
    other = setdiff(1:3,a);
    c(a) = ((-s(other(1)))*(-s(other(2)))) / ...
           ((s(a)-s(other(1)))*(s(a)-s(other(2))));
end
end
