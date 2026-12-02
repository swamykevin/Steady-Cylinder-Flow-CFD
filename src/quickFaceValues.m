function [qFace,qUpwind] = quickFaceValues(q,F,grid,innerValue,outerValue,bounded)
%QUICKFACEVALUES Upwind-biased quadratic interpolation at internal faces.
%
% General Lagrange weights are used on stretched radial lines. The usual
% [-1/8, 6/8, 3/8] QUICK coefficients are recovered in theta.

f = grid.internal;
qP = q(f.P);
qN = q(f.N);

q2p = zeros(f.count,1);
has = f.secondPositive > 0;
q2p(has)=q(f.secondPositive(has));
missing=find(~has);
if ~isempty(missing)
    values=expandValue(innerValue,grid.Nt);
    q2p(missing)=values;
end

q2n = zeros(f.count,1);
has = f.secondNegative > 0;
q2n(has)=q(f.secondNegative(has));
missing=find(~has);
if ~isempty(missing)
    values=expandValue(outerValue,grid.Nt);
    q2n(missing)=values;
end

qPositive = f.cPositive(:,1).*q2p + ...
            f.cPositive(:,2).*qP + ...
            f.cPositive(:,3).*qN;
qNegative = f.cNegative(:,1).*qP + ...
            f.cNegative(:,2).*qN + ...
            f.cNegative(:,3).*q2n;

if bounded
    qPositive=max(min(qPositive,max([q2p qP qN],[],2)), ...
                              min([q2p qP qN],[],2));
    qNegative=max(min(qNegative,max([qP qN q2n],[],2)), ...
                              min([qP qN q2n],[],2));
end

positive = F >= 0;
qFace = qNegative;
qFace(positive)=qPositive(positive);
qUpwind=qN;
qUpwind(positive)=qP(positive);
end

function a=expandValue(value,N)
if isscalar(value)
    a=repmat(value,N,1);
else
    a=value(:);
end
end
