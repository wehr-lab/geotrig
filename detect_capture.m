function capture_frames=detect_capture(metadata, filename, M)

% usage: capture_frames=detect_capture(metadata, filename, [M]);
% returns capture frame (the one at the end of each trial) in absolute frames,
% one per metadata row whose filename is found, in metadata order
% M (optional) = map_frames_to_metadata(metadata, filename), to reuse across helpers

fprintf('detecting capture frames... ')
if nargin < 3 || isempty(M), M = map_frames_to_metadata(metadata, filename); end
mdNames = string(metadata.filename);
capture_frames = nan(height(metadata), 1);
found = false(height(metadata), 1);
for i = 1:height(metadata)
    hit = contains(M.ufiles, mdNames(i));
    if any(hit)
        found(i) = true;
        capture_frames(i) = metadata.captureframe(i) + min(M.firstFrame(hit));  % first frame of that trial
    end
end
capture_frames = capture_frames(found);
fprintf('done. found %d capture frames\n', length(capture_frames))
