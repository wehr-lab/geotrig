function [lightdark light dark] = get_lightdark(filename, localframe, num_geoframes, metadata, M)

% usage: [lightdark light dark] = get_lightdark(filename, localframe, num_geoframes, metadata, [M]);
% determine light or dark condition for every frame
% lightdark is 1 for light, 2 for dark, 0 for other
% light and dark are logicals (1 when true)
% M (optional) = map_frames_to_metadata(metadata, filename), to reuse across helpers

tic
fprintf('\ngetting light/dark frames... ')
if nargin < 5 || isempty(M), M = map_frames_to_metadata(metadata, filename); end
ok = M.frameRow > 0;
lightdark = zeros(num_geoframes, 1);
lightdark(ok) = metadata.condition(M.frameRow(ok));
fprintf(' done (%.0f sec)', toc)
light = lightdark == 1;
dark = lightdark == 2;
