function removed = Murat_removeEmptyFolders(rootFolder)
% function removed = Murat_removeEmptyFolders(rootFolder)
%
% REMOVES every empty sub-folder of rootFolder, bottom-up: a folder that
% only contains empty folders is removed as well. rootFolder itself is
% never removed.
%
% Input parameters:
%    rootFolder:    output folder of the run (Murat.input.label)
%
% Output parameters:
%    removed:       cell array with the paths of the removed folders

removed     =   {};
if ~isfolder(rootFolder)
    return
end

items       =   dir(rootFolder);
items       =   items([items.isdir] & ~ismember({items.name}, {'.','..'}));
for i = 1:numel(items)
    removed = [removed; removeIfEmpty(fullfile(rootFolder, items(i).name))]; %#ok<AGROW>
end

if ~isempty(removed)
    fprintf('Removed %d empty folder(s) in "%s"\n', numel(removed), rootFolder);
end
end

function removed = removeIfEmpty(folder)
% Clean the children first, then check whether the folder is now empty
removed     =   {};
items       =   dir(folder);
items       =   items(~ismember({items.name}, {'.','..'}));
subFolders  =   items([items.isdir]);
for i = 1:numel(subFolders)
    removed = [removed; removeIfEmpty(fullfile(folder, subFolders(i).name))]; %#ok<AGROW>
end

items       =   dir(folder);
if all(ismember({items.name}, {'.','..'}))
    [ok, msg] = rmdir(folder);
    if ok
        removed = [removed; {folder}];
    else
        warning('MuRAT:removeEmptyFolders', ...
            'Could not remove %s: %s', folder, msg);
    end
end
end
