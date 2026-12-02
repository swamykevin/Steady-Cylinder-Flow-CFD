function fig=plotOGrid(grid,cfg)
%PLOTOGRID Display the complete body-fitted O-grid and a wall close-up.

fig=figure('Color','w','Name','Cylinder O-grid');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile;
drawGrid(false);
title(sprintf('Complete O-grid: %dx%d cells',grid.Nr,grid.Nt));
axis([-cfg.physics.Rout cfg.physics.Rout ...
      -cfg.physics.Rout cfg.physics.Rout]/cfg.physics.D);

nexttile;
drawGrid(true);
title('Near-cylinder grid clustering');
axis(1.5*[-1 1 -1 1]);

    function drawGrid(showAllTheta)
        hold on;
        t=linspace(0,2*pi,600);
        for ii=1:numel(grid.rf)
            plot(grid.rf(ii)*cos(t)/cfg.physics.D, ...
                 grid.rf(ii)*sin(t)/cfg.physics.D, ...
                 'Color',[0.72 0.76 0.82],'LineWidth',0.35);
        end
        if showAllTheta
            stride=max(1,round(grid.Nt/96));
        else
            stride=max(1,round(grid.Nt/48));
        end
        for jj=1:stride:grid.Nt
            plot([grid.rf(1) grid.rf(end)]*cos(grid.thetaF(jj))/cfg.physics.D, ...
                 [grid.rf(1) grid.rf(end)]*sin(grid.thetaF(jj))/cfg.physics.D, ...
                 'Color',[0.55 0.61 0.70],'LineWidth',0.35);
        end
        fill(cfg.physics.Rcyl*cos(t)/cfg.physics.D, ...
             cfg.physics.Rcyl*sin(t)/cfg.physics.D,'w', ...
             'EdgeColor','k','LineWidth',1.0);
        axis equal; box on;
        xlabel('x/D'); ylabel('y/D');
    end
end
