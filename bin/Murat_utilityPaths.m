function addList = Murat_utilityPaths(rootFolder)
% function addList = Murat_utilityPaths(rootFolder)
%
% LISTS the sub-folders of rootFolder (normally Utilities_Matlab) that
% MuRAT adds to the MATLAB path: folders that contain at least one .m
% file, excluding version-control, hidden and 'private' folders.
%
% The exclusions are checked on the path relative to rootFolder, so the
% location of the repository does not matter (e.g. /private/tmp on macOS
% or a clone inside a hidden folder).
%
% Input parameters:
%    rootFolder:    folder to scan
%
% Output parameters:
%    addList:       cell array of absolute folder paths

parts   =   strsplit(genpath(rootFolder), pathsep);
parts   =   parts(~cellfun(@isempty, parts));

keepMask    =   false(size(parts));
for k = 1:numel(parts)
    p       =   parts{k};
    rel     =   p(numel(rootFolder)+1:end);
    names   =   split(rel, filesep);
    names   =   names(~cellfun(@isempty, names));
    isBad   =   any(startsWith(names, '.')) || ...
        any(strcmpi(names, 'private'));
    % fast check for .m files (not recursive)
    if ~isBad && ~isempty(dir(fullfile(p, '*.m')))
        keepMask(k) = true;
    end
end

addList     =   parts(keepMask);
end
