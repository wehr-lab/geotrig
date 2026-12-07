%% VERIFY_METADATA_MAPPING
% Checks that the fast metadata helpers (map_frames_to_metadata + the four
% rewritten helpers) give exactly the same outputs as the previous versions,
% and times both. The previous versions are kept below, verbatim, as
% old_* local functions.
%
% Run after loading the dataframe, i.e. with these in the workspace:
%   metadata, localframe, num_geoframes, filename
% The old versions are slow (that is the point), so expect the "old" timings
% to take a while.

tic; M = map_frames_to_metadata(metadata, filename); tMap = toc;

tic; cpN = get_cricket_present_frames(metadata, localframe, num_geoframes, filename, M); tN(1) = toc;
tic; lsN = get_laseron(filename, localframe, num_geoframes, metadata, M);              tN(2) = toc;
tic; [ldN, lN, dN] = get_lightdark(filename, localframe, num_geoframes, metadata, M);  tN(3) = toc;
tic; capN = detect_capture(metadata, filename, M);                                    tN(4) = toc;

tic; cpO = old_get_cricket_present_frames(metadata, localframe, num_geoframes, filename); tO(1) = toc;
tic; lsO = old_get_laseron(filename, localframe, num_geoframes, metadata);              tO(2) = toc;
tic; [ldO, lO, dO] = old_get_lightdark(filename, localframe, num_geoframes, metadata);  tO(3) = toc;
tic; capO = old_detect_capture(metadata, filename);                                     tO(4) = toc;

names = {'get_cricket_present_frames','get_laseron','get_lightdark','detect_capture'};
same = [isequal(cpN, cpO), isequal(lsN, lsO), isequal(ldN, ldO) && isequal(lN, lO) && isequal(dN, dO), ...
        isequaln(capN, capO)];
fprintf('\n\nmap_frames_to_metadata (shared, once): %.1f s\n', tMap);
fprintf('%28s %10s %10s %10s\n', 'helper', 'old (s)', 'new (s)', 'identical');
for k = 1:4
    fprintf('%28s %10.1f %10.2f %10s\n', names{k}, tO(k), tN(k), string(same(k)));
end
if all(same), fprintf('\nAll outputs identical.\n'); else, fprintf('\nMISMATCH: inspect the helpers marked false.\n'); end

%% ---------------- previous versions (verbatim) ----------------
function [cricket_present]=old_get_cricket_present_frames(metadata, localframe, num_geoframes, filename)
cricket_present=zeros(num_geoframes, 1);
for i=1:height(metadata)
    cricketdrop = metadata{i, 'cricketdrop'};
    captureframe = metadata{i, 'captureframe'};
    fname=string(metadata{i, 'filename'});
    trialframes=find(contains(string(filename), fname));
    cricket_present(trialframes) = (localframe(trialframes) > cricketdrop) & (localframe(trialframes) < captureframe)  ;
end
end

function [laseron] = old_get_laseron(filename, localframe, num_geoframes, metadata)
laseron=zeros(num_geoframes, 1);
for i=1:height(metadata)
    laser_value = metadata{i, 'laser_value'};
    fname=metadata{i, 'filename'};
    trialframes=find(contains(string(filename), string(fname)));
    laseron(trialframes) = laser_value ;
end
laseron(isnan(laseron))=0;
laseron=logical(laseron);
end

function [lightdark, light, dark] = old_get_lightdark(filename, localframe, num_geoframes, metadata)
lightdark=zeros(num_geoframes, 1);
for i=1:height(metadata)
    condition = metadata{i, 'condition'};
    fname=string(metadata{i, 'filename'});
    trialframes=find(contains(string(filename), fname));
    lightdark(trialframes) = condition ;
end
light=lightdark==1;
dark=lightdark==2;
end

function capture_frames=old_detect_capture(metadata, filename)
capture_frames=[];
for i=1:height(metadata)
    fn=metadata{i, 'filename'};
    capframe=metadata{i, 'captureframe'};
    startframe=(find(contains(string(filename), string(fn)), 1));
    if ~isempty(startframe)
        capture_frames=[capture_frames capframe+startframe];
    end
end
capture_frames=capture_frames(:);
end
