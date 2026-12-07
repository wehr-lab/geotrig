function [laseron] = get_laseron(filename, localframe, num_geoframes, metadata, M)

% usage: [laseron] = get_laseron(filename, localframe, num_geoframes, metadata, [M]);
% determine laser on or off condition for every frame
% laseron is 1 for on, 0 for off, it's a logical
% M (optional) = map_frames_to_metadata(metadata, filename), to reuse across helpers

tic
fprintf('\ngetting laseron frames... ')
if nargin < 5 || isempty(M), M = map_frames_to_metadata(metadata, filename); end
ok = M.frameRow > 0;
laseron = zeros(num_geoframes, 1);
laseron(ok) = metadata.laser_value(M.frameRow(ok));
fprintf(' done (%.0f sec)', toc)
laseron(isnan(laseron)) = 0;
laseron = logical(laseron);
