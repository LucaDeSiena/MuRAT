function gap = Murat_checkVelocityCoverage(xModel, yModel, zModel, ...
    xGrid, yGrid, zGrid)
% function gap = Murat_checkVelocityCoverage(xModel, yModel, zModel, ...
%     xGrid, yGrid, zGrid)
%
% CHECKS that a 3D velocity model covers the propagation grid. Murat_rescale
% fills grid nodes outside the model by copying the nearest model value, so
% rays near the edges travel through velocities that were never defined.
% When the grid extends beyond the model by more than half a grid step on
% any side, the function warns (MuRAT:velocityModelCoverage) and lists the
% sides and distances. Pad the velocity model, or shrink the grid.
%
% Input parameters:
%    xModel, yModel, zModel:    coordinates of the velocity-model nodes (m;
%                               z is altitude, positive up)
%    xGrid, yGrid, zGrid:       coordinate vectors of the propagation grid (m)
%
% Output parameters:
%    gap:   struct with fields west, east, south, north, top, bottom: how far
%           (m) the grid extends beyond the model on each side; 0 when the
%           model covers that side.
%
% Example:
%    gap = Murat_checkVelocityCoverage(x, y, z, xp, yp, zp);

tol         =   [halfStep(xGrid) halfStep(yGrid) halfStep(zGrid)];

gap.west    =   max(0, min(xModel) - min(xGrid));
gap.east    =   max(0, max(xGrid) - max(xModel));
gap.south   =   max(0, min(yModel) - min(yGrid));
gap.north   =   max(0, max(yGrid) - max(yModel));
gap.top     =   max(0, max(zGrid) - max(zModel));
gap.bottom  =   max(0, min(zModel) - min(zGrid));

sides       =   fieldnames(gap);
axisOf      =   [1 1 2 2 3 3];
msg         =   {};
for k = 1:numel(sides)
    if gap.(sides{k}) > tol(axisOf(k))
        msg{end+1}  =   sprintf('%s by %.1f km', sides{k}, ...
            gap.(sides{k})/1000); %#ok<AGROW>
    end
end

if ~isempty(msg)
    warning('MuRAT:velocityModelCoverage', ...
        ['The propagation grid extends beyond the 3D velocity model ' ...
        '(%s). Velocities there are copied from the nearest model ' ...
        'nodes. Pad the velocity model or shrink the grid.'], ...
        strjoin(msg, ', '));
end
end

function h = halfStep(v)
% Half the grid spacing along one axis (0 for a single node).
v   =   unique(v(:));
if numel(v) < 2
    h   =   0;
else
    h   =   min(diff(v))/2;
end
end
