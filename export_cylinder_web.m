function export_cylinder_web(matFile)
% Export the original MATLAB steady-flow result without changing the solver.
root = fileparts(mfilename('fullpath'));
if nargin < 1
    matFile = fullfile(root,'results','cylinder_Re200_solution.mat');
end
s = load(matFile,'cfg','grid','result','nsHistory');
g = s.grid; r = s.result; c = s.cfg; h = s.nsHistory;
D = c.physics.D; U = c.physics.Uinf;
d = struct('kind','matlab','nr',g.Nr,'nt',g.Nt, ...
    'rf',g.rf(:)'/D,'rc',g.rc(:)'/D,'R',c.physics.Rout/D, ...
    'Re',c.physics.ReD,'beta',c.grid.stretchBeta, ...
    'x',g.X(:)'/D,'y',g.Y(:)'/D, ...
    'u',r.uOverUinf(:)','v',r.vOverUinf(:)', ...
    'cp',r.Cp(:)','omega',r.omegaDOverU(:)', ...
    'phi',r.phiPotential(:)'/(U*D), ...
    'history',h,'forces',r.forceCoefficients,'finalResidual',r.finalResidual);
assert(all(isfinite([d.u,d.v,d.cp,d.omega,d.phi])), 'Nonfinite fields; export aborted.');
assert(abs(c.physics.Rcyl/D-0.5)<1e-10,'Expected cylinder radius D/2.');
% Embed as a local script, so the viewer also works via file:// in a browser.
folder = fullfile(root,'docs'); if ~exist(folder,'dir'), mkdir(folder); end
file = fullfile(folder,'cylinder-results.js');
fid = fopen(file,'w'); assert(fid>=0,'Cannot open export file.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'window.CYLINDER_RESULTS = %s;\n',jsonencode(d));
fprintf('Exported Re = %g, grid %d x %d to %s\n',d.Re,d.nr,d.nt,file);
end
