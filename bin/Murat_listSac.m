function [listWithFolder, listNoFolder, skipped] = Murat_listSac(directory)
% function [listWithFolder, listNoFolder, skipped] = Murat_listSac(directory)
%
% LISTS the SAC files in a data folder. A file counts as SAC when its
% extension is .sac in any case (.sac, .SAC, .Sac), so the list is the same
% on case-sensitive (Linux) and case-insensitive (macOS, Windows) file
% systems. Hidden files (names starting with '.') and sub-folders are
% ignored. Any other visible file is returned in skipped: MuRAT would read
% it as a SAC header and fail with a misleading out-of-memory error.
%
% Input parameters:
%    directory:         folder containing the SAC data
%
% Output parameters:
%    listWithFolder:    full paths of the SAC files (cell, column)
%    listNoFolder:      bare names of the SAC files (cell, column)
%    skipped:           bare names of visible non-SAC files (cell, column)
%
% Example:
%    [files, names, skipped] = Murat_listSac('sac_Toba');

d                   =   dir(directory);
d                   =   d(~[d.isdir]);
names               =   {d.name}.';
folders             =   {d.folder}.';

visible             =   ~startsWith(names, '.');
[~, ~, ext]         =   cellfun(@fileparts, names, 'UniformOutput', false);
isSac               =   visible & strcmpi(ext, '.sac');

if any(isSac)
    listWithFolder  =   fullfile(folders(isSac), names(isSac));
else
    listWithFolder  =   {};
end
listNoFolder        =   names(isSac);
skipped             =   names(visible & ~isSac);

% fullfile returns a char for a single file: keep a cell in every case
if ischar(listWithFolder)
    listWithFolder  =   {listWithFolder};
end
listWithFolder      =   reshape(listWithFolder, [], 1);
listNoFolder        =   reshape(listNoFolder, [], 1);
skipped             =   reshape(skipped, [], 1);
end
