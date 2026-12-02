function fig=plotLaplacePotential(potential,mesh,cfg)
%PLOTLAPLACEPOTENTIAL Plot the potential-flow hybrid initializer.

fig=figure('Color','w','Name','Laplace potential initialization');
ax=axes('Parent',fig);
phi=reshape(potential.phi,mesh.Nr,mesh.Nt)/( ...
    cfg.physics.Uinf*cfg.physics.D);
X=[mesh.X mesh.X(:,1)]/cfg.physics.D;
Y=[mesh.Y mesh.Y(:,1)]/cfg.physics.D;
phi=[phi phi(:,1)];

contourf(ax,X,Y,phi,cfg.plot.levels,'LineStyle','none');
hold(ax,'on');
t=linspace(0,2*pi,300);
fill(ax,cfg.physics.Rcyl*cos(t)/cfg.physics.D, ...
    cfg.physics.Rcyl*sin(t)/cfg.physics.D,'w', ...
    'EdgeColor','k','LineWidth',0.8);
axis(ax,'equal');
% axis(ax,cfg.plot.window);
box(ax,'on');
colormap(ax,cfg.plot.colormap);
colorbar(ax);
phiLimit=max(abs(cfg.plot.window(1:2)));
clim(ax,[-phiLimit phiLimit]);
title(ax,'Laplace potential, \phi/(U_\inftyD)','Interpreter','tex');
xlabel(ax,'x/D'); ylabel(ax,'y/D');
end
