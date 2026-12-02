function [x,y] = localCellCentres(grid,nExpected)
%LOCALCELLCENTRES Extract cell-centre coordinates from common grid layouts.

candidatePairs = { ...
    'xc','yc'; ...
    'xC','yC'; ...
    'Xc','Yc'; ...
    'xcell','ycell'; ...
    'xCell','yCell'; ...
    'cellX','cellY'; ...
    'x','y'; ...
    'X','Y'};

for i = 1:size(candidatePairs,1)
    xf = candidatePairs{i,1};
    yf = candidatePairs{i,2};
    if isfield(grid,xf) && isfield(grid,yf)
        xv = grid.(xf);
        yv = grid.(yf);
        if isnumeric(xv) && isnumeric(yv) && ...
                numel(xv)==nExpected && numel(yv)==nExpected
            x = xv(:);
            y = yv(:);
            return;
        end
    end
end

centroidNames = {'centroid','centroids','cellCenter','cellCenters', ...
    'cellCentre','cellCentres'};
for i = 1:numel(centroidNames)
    f = centroidNames{i};
    if isfield(grid,f)
        c = grid.(f);
        if isnumeric(c) && size(c,1)==nExpected && size(c,2)>=2
            x = c(:,1);
            y = c(:,2);
            return;
        end
    end
end

error(['plotPotentialUVP:CellCentresNotFound: could not identify ', ...
    'cell-centre x/y coordinates in grid. Add the actual field ', ...
    'names to localCellCentres().']);
end
