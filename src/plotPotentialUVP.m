function fig = plotPotentialUVP(potential,grid,cfg)
%PLOTPOTENTIALUVP Plot u, v and p immediately after potential-flow solve.
% The routine is intentionally local to the driver so no additional source
% file is required. It accepts the most common cell-centre field names used
% in structured/FVM grids and falls back to a centroid array when present.

[x,y] = localCellCentres(grid,numel(potential.u));

u = potential.u(:);
v = potential.v(:);
p = potential.p(:);

Uinf = cfg.physics.Uinf;
D = cfg.physics.D;

% Plot dimensional p as requested. u and v are normalized by Uinf so
% they can be compared directly across cases.
values = {u./Uinf, v./Uinf, p};
labels = {'u/U_\infty','v/U_\infty','p'};
titles = {'Potential-flow u','Potential-flow v','Potential-flow pressure'};

% Interpolate cell-centred O-grid values to a Cartesian display grid.
% This affects visualization only; the numerical potential solution is
% not altered.
nPlot = 350;
xMin = min(x); xMax = max(x);
yMin = min(y); yMax = max(y);
[Xq,Yq] = meshgrid(linspace(xMin,xMax,nPlot), ...
    linspace(yMin,yMax,nPlot));

R = 0.5*D;
insideCylinder = hypot(Xq,Yq) < R;

fig = figure('Name','Potential-flow initializer: u, v, p', ...
    'Color','w');
tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');

for k = 1:3
    F = scatteredInterpolant(x,y,values{k},'linear','none');
    Zq = F(Xq,Yq);
    Zq(insideCylinder) = NaN;

    nexttile;
    contourf(Xq./D,Yq./D,Zq,40,'LineColor','none');
    hold on;
    th = linspace(0,2*pi,400);
    fill((R/D)*cos(th),(R/D)*sin(th),[1 1 1], ...
        'EdgeColor','k','LineWidth',1.0);
    hold off;
    axis equal tight;
    xlabel('x/D');
    ylabel('y/D');
    title(titles{k});
    cb = colorbar;
    cb.Label.String = labels{k};
    box on;
end

sgtitle('Potential-flow fields before Navier--Stokes iterations');
end