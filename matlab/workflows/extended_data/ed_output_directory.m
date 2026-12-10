function out=ed_output_directory(requested)
% Require a fresh external destination for data-derived results.
out=char(java.io.File(requested).getCanonicalPath());
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
root=char(java.io.File(root).getCanonicalPath());
assert(~strcmpi(out,root) && ~startsWith(lower(out),[lower(root) filesep]), ...
    'Choose an output directory outside the code checkout');
assert(~exist(out,'file') && ~exist(out,'dir'),'Output already exists; choose a new directory');
[ok,msg]=mkdir(out);assert(ok,msg);
end
