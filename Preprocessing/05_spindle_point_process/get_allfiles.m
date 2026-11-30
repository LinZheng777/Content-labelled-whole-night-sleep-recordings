function fileList = get_allfiles(dirName,file_type)
% List regular files recursively with the requested extension.
    entries = dir(fullfile(dirName, '**', ['*' file_type]));
    entries = entries(~[entries.isdir]);
    fileList = arrayfun(@(f) fullfile(f.folder,f.name),entries,'UniformOutput',false);
end
