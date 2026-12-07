function M = map_frames_to_metadata(metadata, filename)

% usage: M = map_frames_to_metadata(metadata, filename);
%
% maps every frame to its row in metadata, once, so the per-frame helpers
% (get_cricket_present_frames, get_laseron, get_lightdark, detect_capture)
% don't each search millions of frame filenames once per trial.
% Pass M as the last argument to those helpers; they compute it themselves
% if it is left out.
%
% M.frameRow   numframes x 1, metadata row of each frame (0 = no match)
% M.ufiles     unique frame filenames (string)
% M.fileIdx    numframes x 1, index of each frame's file in M.ufiles
% M.firstFrame first frame index of each unique file
% Matching rule is the same as before: a frame belongs to metadata row i if
% its filename contains metadata.filename{i}; if several rows match, the
% last one wins.

tic
fprintf('mapping frames to metadata rows... ')
[M.ufiles, M.firstFrame, M.fileIdx] = unique(string(filename(:)));   % firstFrame = first occurrence
mdNames = string(metadata.filename);
fileRow = zeros(numel(M.ufiles), 1);
for i = 1:height(metadata)
    fileRow(contains(M.ufiles, mdNames(i))) = i;                    % search ~1000 names, not every frame
end
M.frameRow = fileRow(M.fileIdx);
fprintf(' done (%.1f sec): %d files, %d with metadata\n', toc, numel(M.ufiles), nnz(fileRow))
