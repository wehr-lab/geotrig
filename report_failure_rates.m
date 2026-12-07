%% =========================================================================
%  REPORT_FAILURE_RATES
%  Per-mouse capture failure rates from metadata, to find the mouse excluded
%  by the methods rule ("excluded if they failed to capture crickets on more
%  than 40% of trials") and to reproduce the laser on vs off failure-rate
%  panels (Fig. 1G, I) for comparison with Molly's figure.
%
%  Failure = trial with no capture. Default definition: captureT is NaN.
%  If metadata also has captureframe, the two definitions are cross-checked.
%
%  INPUT: metadata (workspace table, as loaded by geotrig_load_dataframe.m),
%  or it is read from dataroot/metadata_alltrials.csv.
%  Columns used: filename, laser_value, condition (1 light, 2 dark),
%  captureT (and captureframe if present). Mouse and session date are parsed
%  from filename ("YYYY-MM-DD_..._mouse-####").
%
%  Two trial sets are reported, because baseline trials are all laser off:
%    all trials       every trial in metadata
%    laser days       only sessions (mouse x date) that contain >= 1 laser trial
%  Molly's Fig. 1G-J compares laser on vs off within the activation phase,
%  so "laser days" is the set to compare with her figure.
%
%  OUTPUTS: figure (PDF), per-mouse table (CSV); every file written is listed.
% =========================================================================

%% 0. PARAMETERS -----------------------------------------------------------
excludeThresh = 0.40;       % methods: excluded if failure rate > 40%
excludeOn     = 'all';      % which trial set the exclusion rule uses: 'all' or 'laserdays'
dataroot      = '/Volumes/Projects/PreyCapture/ZIActivation';
if ~exist('metadata', 'var')
    metadata = readtable(fullfile(dataroot, 'metadata_alltrials.csv'), 'Delimiter', ',');
end
if ~exist('outputrootdir','var') || ~exist(outputrootdir,'dir'), outputrootdir = pwd; end
written = {};                % every file this script writes, listed at the end

vn = metadata.Properties.VariableNames;
fprintf('\nmetadata: %d trials\ncolumns: %s\n', height(metadata), strjoin(vn, ', '));

%% 1. FAILURE DEFINITION ---------------------------------------------------
iCT = find(strcmpi(vn, 'captureT'), 1);
if isempty(iCT), error('No captureT column in metadata; set the failure definition by hand.'); end
capT = metadata.(vn{iCT});
if iscell(capT) || isstring(capT), capT = str2double(capT); end
fail = isnan(capT);
fprintf('failure = captureT is NaN: %d of %d trials (%.1f%%)\n', nnz(fail), numel(fail), 100*mean(fail));
iCF = find(strcmpi(vn, 'captureframe'), 1);
if ~isempty(iCF)
    cf = metadata.(vn{iCF}); if iscell(cf) || isstring(cf), cf = str2double(cf); end
    failCF = isnan(cf) | cf == 0;
    fprintf('cross-check, captureframe NaN or 0: %d trials; disagree with captureT on %d trials\n', ...
        nnz(failCF), nnz(failCF ~= fail));
end

%% 2. TRIAL ATTRIBUTES ------------------------------------------------------
fn = cellstr(string(metadata.filename));
tokM = regexp(fn, 'mouse-(\d+)', 'tokens', 'once');
tokD = regexp(fn, '(\d{4}-\d{2}-\d{2})', 'tokens', 'once');
mouse = nan(numel(fn),1); sessDate = strings(numel(fn),1);
for k = 1:numel(fn)
    if ~isempty(tokM{k}), mouse(k) = str2double(tokM{k}{1}); end
    if ~isempty(tokD{k}), sessDate(k) = string(tokD{k}{1}); end
end
lv = metadata.laser_value; if iscell(lv), lv = str2double(lv); end
laser = ~isnan(lv) & lv ~= 0;
cond = metadata.condition;  dark = cond == 2;
valid = ~isnan(mouse) & ismember(cond, [1 2]);
fprintf('valid trials (mouse parsed, condition light/dark): %d; mice: %s\n', nnz(valid), mat2str(unique(mouse(valid))'));
if any(sessDate(valid) == ""), warning('%d valid trials have no date in filename; laser-day filter treats them as their own session.', nnz(sessDate(valid) == "")); end

% laser days: mouse x date sessions with at least one laser trial
sessKey = string(mouse) + "_" + sessDate;
[us, ~, si] = unique(sessKey);
sessHasLaser = accumarray(si, double(laser), [numel(us) 1], @max) > 0;
laserDay = sessHasLaser(si);
fprintf('laser days: %d of %d sessions; %d of %d valid trials\n', nnz(sessHasLaser), numel(us), nnz(valid & laserDay), nnz(valid));

%% 3. PER-MOUSE FAILURE RATES -----------------------------------------------
mice = unique(mouse(valid));
nM = numel(mice);
sets = {valid, valid & laserDay}; setNames = {'all trials', 'laser days'};
FR = nan(nM, 4, 2); NT = zeros(nM, 4, 2);      % mouse x [light off, light on, dark off, dark on] x set
FRall = nan(nM, 2); NTall = zeros(nM, 2);       % mouse x set, all conditions pooled
cIdx = 1 + 2*dark + laser;
for s = 1:2
    for m = 1:nM
        sel = sets{s} & mouse == mice(m);
        NTall(m,s) = nnz(sel); FRall(m,s) = mean(fail(sel));
        for c = 1:4
            selc = sel & cIdx == c;
            NT(m,c,s) = nnz(selc);
            if any(selc), FR(m,c,s) = mean(fail(selc)); end
        end
    end
end
sx = find(strcmp({'all','laserdays'}, excludeOn));
excluded = FRall(:,sx) > excludeThresh;
fprintf('\n=== Per-mouse failure rates (exclusion rule applied to: %s, threshold %.0f%%) ===\n', setNames{sx}, 100*excludeThresh);
fprintf('%8s %8s %8s %8s %10s %10s %10s %10s %9s\n', 'mouse', 'n all', 'FR all', 'FR lday', 'light off', 'light on', 'dark off', 'dark on', 'excluded');
[~, ord] = sort(FRall(:,sx), 'descend');
for m = ord'
    fprintf('%8d %8d %8.3f %8.3f %10.3f %10.3f %10.3f %10.3f %9s\n', mice(m), NTall(m,1), FRall(m,1), FRall(m,2), ...
        FR(m,1,2), FR(m,2,2), FR(m,3,2), FR(m,4,2), string(excluded(m)));
end
fprintf('(per-condition columns use laser days)\n');
fprintf('mice over threshold: %s\n', mat2str(mice(excluded)'));

%% 4. LASER ON VS OFF, PER LIGHTING -----------------------------------------
lightNames = {'Light','Dark'};
fprintf('\n=== Failure rate, laser off vs on (laser days) ===\n');
P = nan(2, 2, 2);   % lighting x {signrank, ranksum} x {all mice, included only}
for lt = 0:1
    off = FR(:, 2*lt+1, 2); on = FR(:, 2*lt+2, 2);
    grp = {true(nM,1), ~excluded}; grpN = {'all mice', 'included'};
    for g = 1:2
        k = grp{g} & ~isnan(off) & ~isnan(on);
        P(lt+1,1,g) = signrank(on(k), off(k));
        P(lt+1,2,g) = ranksum(on(k), off(k));
        fprintf('  %s, %s (n=%d): off %.3f, on %.3f (mouse means); signed-rank p = %.3g, rank-sum p = %.3g\n', ...
            lightNames{lt+1}, grpN{g}, nnz(k), mean(off(k)), mean(on(k)), P(lt+1,1,g), P(lt+1,2,g));
    end
end

%% 5. FIGURE ---------------------------------------------------------------
cOff = [0 0 0]; cOn = [0 0.6 0.9]; cEx = [0.85 0.2 0.2];
fig = figure('Name', 'Failure rates', 'Color', 'w', 'Position', [100 100 1700 600]);
set(fig, 'DefaultAxesFontSize', 18, 'DefaultTextFontSize', 18);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% A: per-mouse overall failure rate, exclusion threshold
nexttile; hold on;
b = bar(1:nM, FRall(ord, sx), 'FaceColor', 'flat');
b.CData = repmat([0.6 0.6 0.6], nM, 1); b.CData(excluded(ord), :) = repmat(cEx, nnz(excluded), 1);
yline(excludeThresh, '--k', sprintf('%.0f%%', 100*excludeThresh), 'LabelHorizontalAlignment', 'left', 'FontSize', 18);
set(gca, 'XTick', 1:nM, 'XTickLabel', string(mice(ord)), 'XTickLabelRotation', 45);
ylabel('Failure rate'); ylim([0 max(0.6, max(FRall(:,sx))*1.1)]);
title(sprintf('A. Per mouse (%s)', setNames{sx})); box off;

% B, C: laser off vs on, light and dark (laser days)
for lt = 0:1
    nexttile; hold on;
    off = FR(:, 2*lt+1, 2); on = FR(:, 2*lt+2, 2);
    for m = 1:nM
        col = [0.6 0.6 0.6]; if excluded(m), col = cEx; end
        plot([1 2], [off(m) on(m)], '-', 'Color', col, 'LineWidth', 1.5);
    end
    inc = ~excluded;
    plot(ones(nnz(inc),1), off(inc), 'o', 'MarkerFaceColor', cOff, 'MarkerEdgeColor', cOff, 'MarkerSize', 9);
    plot(2*ones(nnz(inc),1), on(inc), 'o', 'MarkerFaceColor', cOn, 'MarkerEdgeColor', cOn, 'MarkerSize', 9);
    if any(excluded)
        plot(ones(nnz(excluded),1), off(excluded), 'o', 'MarkerFaceColor', cEx, 'MarkerEdgeColor', cEx, 'MarkerSize', 9);
        plot(2*ones(nnz(excluded),1), on(excluded), 'o', 'MarkerFaceColor', cEx, 'MarkerEdgeColor', cEx, 'MarkerSize', 9);
    end
    errorbar([0.75 2.25], [mean(off(inc),'omitnan') mean(on(inc),'omitnan')], ...
        [std(off(inc),'omitnan') std(on(inc),'omitnan')] ./ sqrt(nnz(inc)), 'ks', 'MarkerFaceColor', 'k', 'LineWidth', 2, 'MarkerSize', 10);
    set(gca, 'XTick', [1 2], 'XTickLabel', {'laser off', 'laser on'}); xlim([0.5 2.5]); ylim([0 1]);
    ylabel('Failure rate');
    title(sprintf('%c. %s: n=%d p=%.2g; n=%d p=%.2g', 'B'+lt, lightNames{lt+1}, nnz(inc), P(lt+1,1,2), nM, P(lt+1,1,1)));
    box off;
end
title(tl, sprintf(['Capture failure (captureT NaN), laser days. Red = excluded (> %.0f%%). ' ...
    'B, C: signed-rank p, included mice then all mice; squares = mean +/- SEM of included'], 100*excludeThresh), 'FontSize', 18);
outFile = fullfile(outputrootdir, 'failure_rates.pdf'); exportgraphics(fig, outFile, 'ContentType', 'vector'); written{end+1} = outFile;

%% 6. EXPORT ---------------------------------------------------------------
Tm = table(mice, NTall(:,1), FRall(:,1), NTall(:,2), FRall(:,2), ...
    FR(:,1,2), FR(:,2,2), FR(:,3,2), FR(:,4,2), NT(:,1,2), NT(:,2,2), NT(:,3,2), NT(:,4,2), excluded, ...
    'VariableNames', {'mouse','n_all','fail_all','n_laserdays','fail_laserdays', ...
    'fail_light_off','fail_light_on','fail_dark_off','fail_dark_on', ...
    'n_light_off','n_light_on','n_dark_off','n_dark_on','excluded'});
outFile = fullfile(outputrootdir, 'failure_rates_per_mouse.csv'); writetable(Tm, outFile); written{end+1} = outFile;
fprintf('\nFiles written:\n'); fprintf('  %s\n', written{:}); fprintf('Done.\n');
