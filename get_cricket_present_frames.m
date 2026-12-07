function [cricket_present]=get_cricket_present_frames(metadata, localframe, num_geoframes, filename, M)

% usage: [cricket_present]=get_cricket_present_frames(metadata, localframe, num_geoframes, filename, [M])
%
% determine cricket_present frames, i.e. 1 in between cricket drop and
% capture frame, and 0 everywhere else
% M (optional) = map_frames_to_metadata(metadata, filename), to reuse across helpers

tic
fprintf('getting cricket-present frames...\n')
if nargin < 5 || isempty(M), M = map_frames_to_metadata(metadata, filename); end
ok = M.frameRow > 0;
cricket_present = zeros(num_geoframes, 1);
r = M.frameRow(ok);
cricket_present(ok) = localframe(ok) > metadata.cricketdrop(r) & localframe(ok) < metadata.captureframe(r);
%frames that are after cricket drop and before captureframe and are on this trial
fprintf(' done (%.0f sec)\n', toc)
