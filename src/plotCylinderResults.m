function figs = plotCylinderResults(result,laplaceHistory,nsHistory,mesh,cfg)
%PLOTCYLINDERRESULTS Plot convergence, force histories and flow contours.
%
% The grid structure is intentionally named "mesh" here. Naming it "grid"
% conflicts with MATLAB's grid command when command syntax is used.

%% Residual histories
figs.residual=figure('Color','w','Name','Solver residuals');
layout=tiledlayout(figs.residual,1,2, ...
    'Padding','compact','TileSpacing','compact');

ax=nexttile(layout);
semilogy(ax,0:numel(laplaceHistory.relative)-1, ...
    laplaceHistory.relative,'LineWidth',1.8,'Color',[0.15 0.45 0.75]);
xlabel(ax,'PCG iteration');
ylabel(ax,'Relative residual');
title(ax,'Potential-flow Laplace equation');
grid(ax,'on'); box(ax,'on');

ax=nexttile(layout);
semilogy(ax,nsHistory.iteration,nsHistory.xMomentum,'LineWidth',1.6); hold(ax,'on');
semilogy(ax,nsHistory.iteration,nsHistory.yMomentum,'LineWidth',1.6);
semilogy(ax,nsHistory.iteration,nsHistory.continuity,'LineWidth',1.6);
semilogy(ax,nsHistory.iteration,max(nsHistory.residualChange,realmin), ...
    '--','LineWidth',1.2,'Color',[0.15 0.15 0.15]);
yline(ax,cfg.solver.nonlinearTol,':','Tolerance','LineWidth',1.1);
xlabel(ax,'Coupled nonlinear iteration');
ylabel(ax,'Nondimensional residual');
title(ax,sprintf('Steady coupled Navier--Stokes, Re_D=%g',cfg.physics.ReD));
legend(ax,'x-momentum','y-momentum','continuity', ...
    '|R_{previous}-R_{current}|','Location','southwest');
grid(ax,'on'); box(ax,'on');

%% Lift and drag histories
figs.forces=figure('Color','w','Name','Cylinder force coefficients');
layout=tiledlayout(figs.forces,2,1, ...
    'Padding','compact','TileSpacing','compact');

ax=nexttile(layout);
plot(ax,nsHistory.iteration,nsHistory.Cd,'LineWidth',1.7, ...
    'Color',[0.80 0.25 0.15]); hold(ax,'on');
plot(ax,nsHistory.iteration,nsHistory.CdPressure,'--','LineWidth',1.2, ...
    'Color',[0.25 0.35 0.70]);
plot(ax,nsHistory.iteration,nsHistory.CdViscous,':','LineWidth',1.5, ...
    'Color',[0.20 0.60 0.35]);
ylabel(ax,'C_D');
title(ax,'Drag-coefficient convergence');
legend(ax,'total','pressure','viscous','Location','best');
grid(ax,'on'); box(ax,'on');

ax=nexttile(layout);
plot(ax,nsHistory.iteration,nsHistory.Cl,'LineWidth',1.7, ...
    'Color',[0.10 0.45 0.70]);
xlabel(ax,'Coupled nonlinear iteration');
ylabel(ax,'C_L');
title(ax,'Lift-coefficient convergence');
grid(ax,'on'); box(ax,'on');

%% Navier--Stokes solution contours
figs.fields=figure('Color','w','Name','Cylinder-flow fields');
layout=tiledlayout(figs.fields,2,2, ...
    'Padding','compact','TileSpacing','compact');

ax=nexttile(layout);
plotScalarField(ax,result.uOverUinf,'u/U_\infty',[-0.5 1.5]);
ax=nexttile(layout);
plotScalarField(ax,result.vOverUinf,'v/U_\infty', ...
    centredLimits(result.vOverUinf,0.8));
ax=nexttile(layout);
plotScalarField(ax,result.Cp,'C_p',[-2.5 1.2]);
ax=nexttile(layout);
plotScalarField(ax,result.omegaDOverU,'\omega_zD/U_\infty', ...
    centredLimits(result.omegaDOverU,8));

    function plotScalarField(axHandle,F,plotTitle,limits)
        X=[mesh.X mesh.X(:,1)]/cfg.physics.D;
        Y=[mesh.Y mesh.Y(:,1)]/cfg.physics.D;
        FF=[F F(:,1)];
        contourf(axHandle,X,Y,FF,cfg.plot.levels,'LineStyle','none');
        hold(axHandle,'on');
        t=linspace(0,2*pi,300);
        fill(axHandle,cfg.physics.Rcyl*cos(t)/cfg.physics.D, ...
             cfg.physics.Rcyl*sin(t)/cfg.physics.D,'w', ...
             'EdgeColor','k','LineWidth',0.8);
        axis(axHandle,'equal');
        axis(axHandle,cfg.plot.window);
        box(axHandle,'on');
        colormap(axHandle,cfg.plot.colormap);
        colorbar(axHandle);
        clim(axHandle,limits);
        title(axHandle,plotTitle,'Interpreter','tex');
        xlabel(axHandle,'x/D'); ylabel(axHandle,'y/D');
    end
end

function lim=centredLimits(F,maximum)
values=sort(abs(F(isfinite(F))));
if isempty(values)
    a=1;
else
    idx=max(1,round(0.99*numel(values)));
    a=min(maximum,max(values(idx),1.0e-6));
end
lim=[-a a];
end
