function S = AS_subsample_support(sub_dir, opt)
% How stable are the calls when the score is computed from random subsets of the genes of its IEG set?
% (see README.md) Reads the output folder of Step_7_AS_IEG_subsampling.R, runs AS_activity on the full set and
% on every draw with the same settings, and gives, per fraction of genes kept, the share of the draws that make
% each call of the full set (AS_call_support, with the draws of one fraction as the neighborhood).
%
%   o = {'level', "cluster", 'meta_file', ..., 'st_file', ..., 'min_cells_replicate', 3, 'min_replicates', 2, ...
%        'thr_num_cl', 10, 'thr_num_st', 20, 'thr_num_b', 15, 'alpha', 0.05};          % the benchmark run's settings
%   S = AS_subsample_support("<Activity_score>/st_rf_F_xlarge_HVG_subsample_rPRG_T_rPRG_H_dPRG_T", ...
%                            'activity', o, 'out_dir', "results/robustness/st_rf_F_xlarge_HVG");
%
% sub_dir   folder with activity_scores_wide.csv, subsample_genes.csv and subsample_settings.csv
%           (and subsample_info.csv, for the score correlations)
% Options   modes      ["cell_original", "animal_ttest"]
%           threshold  Glass's delta cutoff of the calls (1)
%           activity   name-value options for AS_activity; as_dir, gene_sets, save and plot are set here
%           out_dir    "" = no files; else <out_dir>/subsample[_<tag>]/ (and support_<mode>_f<pct>/ in it)
%           tag
%           work_dir   keep the per-draw score files that AS_activity reads in <work_dir>/subsample_scores_<gene_set>/
%                      ("" = a new folder in tempdir, deleted at the end)
% S         struct with tables: summary (mode x fraction), draws (mode x draw: its calls and their agreement with
%           the full set), calls (one row per mode x call of the full set, with its support per fraction),
%           support (AS_call_support results, mode x fraction), settings

arguments
    sub_dir (1, 1) string
    opt.modes (1, :) string = ["cell_original", "animal_ttest"]
    opt.threshold (1, 1) double {mustBeNonnegative} = 1
    opt.activity cell = {}
    opt.out_dir (1, 1) string = ""
    opt.tag (1, 1) string = ""
    opt.work_dir (1, 1) string = ""
end

% Settings, draws and scores written by Step_7_AS_IEG_subsampling.R
need = ["activity_scores_wide.csv", "subsample_genes.csv", "subsample_settings.csv"];
miss = need(~arrayfun(@(f) isfile(fullfile(sub_dir, f)), need));
if ~isempty(miss), error('Not in %s: %s (output of Step_7_AS_IEG_subsampling.R?)', sub_dir, strjoin(miss, ', ')); end
os = delimitedTextImportOptions('NumVariables', 2, 'VariableNames', {'setting', 'value'}, 'VariableTypes', {'string', 'string'}, ...
                                'Delimiter', ',', 'DataLines', [2 Inf]);
st = readtable(fullfile(sub_dir, "subsample_settings.csv"), os);
set_of = @(k) st.value(st.setting == k);
gs = set_of("gene_set"); AS_name = set_of("score");
G = readtable(fullfile(sub_dir, "subsample_genes.csv"), 'TextType', 'string', 'Delimiter', ',');
o = detectImportOptions(fullfile(sub_dir, "activity_scores_wide.csv"), 'TextType', 'string', 'VariableNamingRule', 'preserve');
cols = ["full"; G.draw];
if ~all(ismember(cols, string(o.VariableNames))), error('activity_scores_wide.csv lacks the columns of some draws in subsample_genes.csv'); end
o.DataLines = [2 Inf]; o = setvartype(o, {'cell', 'cell_type', 'condition'}, 'string');
o = setvartype(o, cellstr(cols), 'double'); o = setvaropts(o, cellstr(cols), 'TreatAsMissing', {'NA', ''});
W = readtable(fullfile(sub_dir, "activity_scores_wide.csv"), o);
gsd = [gs; gs + "__" + G.draw];                               % gene-set names of the full set and of the draws
fr = unique(G.fraction)';
fprintf('%s: %d draws (%s of the genes), %d cells\n', gs, height(G), strjoin(compose("%g%%", 100 * fr), ", "), height(W));

% One score file per draw, in the format AS_activity reads
if strlength(opt.work_dir) == 0
    wd = string(tempname); mkdir(wd); cleanup = onCleanup(@() rmdir(wd, 's'));
else                                                          % a subfolder, so no other score file is overwritten
    wd = fullfile(opt.work_dir, "subsample_scores_" + gs); if ~isfolder(wd), mkdir(wd); end
end
for k = 1:numel(cols)
    T = table(W.cell, W.cell_type, W.condition, W.(cols(k)), 'VariableNames', {'cell', 'cell_type', 'condition', char(AS_name)});
    writetable(T, fullfile(wd, "activity_scores_" + gsd(k) + ".csv"));
end

% Calls of the full set and of every draw (one AS_activity run per mode), then their agreement per fraction
ref = struct('gene_set', gs, 'threshold', opt.threshold);
od = ""; if strlength(opt.out_dir) > 0, od = fullfile(opt.out_dir, "subsample" + AS_lib.ternary(strlength(opt.tag) > 0, "_" + opt.tag, "")); end
[summary, draws, calls] = deal(table()); sup = struct('mode', {}, 'fraction', {}, 'S', {});
I = table(); fi = fullfile(sub_dir, "subsample_info.csv");
if isfile(fi)                                                 % score correlations with the full set (R writes NA)
    oi = detectImportOptions(fi, 'TextType', 'string'); oi = setvartype(oi, {'draw'}, 'string');
    oi = setvartype(oi, {'fraction', 'cor_full'}, 'double'); oi = setvaropts(oi, {'fraction', 'cor_full'}, 'TreatAsMissing', {'NA', ''});
    I = readtable(fi, oi);
end
for m = opt.modes
    R = AS_activity(AS_name, m, opt.threshold, opt.activity{:}, 'as_dir', wd, 'gene_sets', gsd', 'save', false, 'plot', "none");
    C = table();
    for f = fr
        dk = G.draw(G.fraction == f); pct = compose("%g", round(100 * f));
        Sf = AS_call_support(R, ref, 'gene_sets', [gs, gs + "__" + dk'], 'thresholds', opt.threshold, ...
                             'out_dir', od, 'tag', m + "_f" + pct, 'show', false);
        if strlength(od) == 0 && ~isempty(Sf.fig), close(Sf.fig); Sf.fig = []; end   % not saved: no hidden figures left
        sup(end + 1) = struct('mode', m, 'fraction', f, 'S', Sf); %#ok<AGROW>
        N = Sf.neighbors; [~, ia] = ismember(gs + "__" + dk, N.gene_set); N = N(ia, :);
        draws = [draws; table(repmat(m, numel(dk), 1), repmat(f, numel(dk), 1), dk, N.n_calls, N.n_same, N.n_opposite, ...
                 N.n_ref_calls_NT, N.recall, N.precision, N.jaccard, N.kappa, 'VariableNames', {'mode', 'fraction', 'draw', ...
                 'n_calls', 'n_same', 'n_opposite', 'n_ref_calls_NT', 'recall', 'precision', 'jaccard', 'kappa'})]; %#ok<AGROW>
        r = Sf.summary; cf = NaN;
        if ~isempty(I), cf = median(I.cor_full(I.draw ~= "full" & abs(I.fraction - f) < 1e-9), 'omitnan'); end
        summary = [summary; table(m, f, numel(dk), r.n_calls, median(N.n_calls), r.support_median, r.share_support_50, ...
                   r.share_support_75, r.share_support_90, r.share_support_100, median(N.recall), median(N.precision), ...
                   median(N.jaccard), min(N.jaccard), max(N.jaccard), cf, 'VariableNames', {'mode', 'fraction', 'n_draws', ...
                   'n_calls_full', 'n_calls_draw_median', 'support_median', 'share_support_50', 'share_support_75', ...
                   'share_support_90', 'share_support_100', 'recall_median', 'precision_median', 'jaccard_median', ...
                   'jaccard_min', 'jaccard_max', 'score_cor_median'})]; %#ok<AGROW>
        c = Sf.calls(:, {'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast', 'call', 'effect', 'support'});
        c = renamevars(c, 'support', "support_f" + pct);
        if isempty(C), C = c; continue, end                    % the same calls (the full set's) for every fraction
        [~, loc] = ismember(c.unit + "|" + c.contrast_i, C.unit + "|" + C.contrast_i);
        C.("support_f" + pct) = nan(height(C), 1); C.("support_f" + pct)(loc) = c.("support_f" + pct);
    end
    calls = [calls; [table(repmat(m, height(C), 1), 'VariableNames', {'mode'}), C]]; %#ok<AGROW>
end

S = struct('summary', summary, 'draws', draws, 'calls', calls, 'support', sup, ...
           'settings', struct('sub_dir', sub_dir, 'gene_set', gs, 'score', AS_name, 'threshold', opt.threshold, ...
                              'subsample', st, 'activity', {opt.activity}));
if strlength(od) > 0
    for f = ["summary", "draws", "calls"], writetable(S.(f), fullfile(od, f + ".csv")); end
    fig = subsample_figure(S, gs, AS_name, opt.threshold);
    exportgraphics(fig, fullfile(od, "subsample.png"), 'Resolution', 200);
    exportgraphics(fig, fullfile(od, "subsample.pdf"), 'ContentType', 'vector'); close(fig);
    fprintf('Tables and figures in %s\n', od);
end
for i = 1:height(summary)
    fprintf('%s, %g%% of the genes: %d calls; %.0f%% made by >= 75%% of the %d draws; median Jaccard %.2f (%.2f-%.2f)\n', ...
            summary.mode(i), 100 * summary.fraction(i), summary.n_calls_full(i), 100 * summary.share_support_75(i), ...
            summary.n_draws(i), summary.jaccard_median(i), summary.jaccard_min(i), summary.jaccard_max(i));
end
end

%% ------------------------------------------------------------------------------------------
function fig = subsample_figure(S, gs, AS_name, thr)
% Left: Jaccard index of every draw with the full set; right: share of the full-set calls made by >= 75% / all draws
ink = [0.2 0.2 0.2]; ink2 = [0.4 0.4 0.4]; colors = [0.85 0.33 0.31; 0.27 0.47 0.70];
fig = figure('Color', [252 252 251] / 255, 'Position', [60 60 1100 460], 'Visible', 'off');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
modes = unique(S.summary.mode, 'stable'); fr = unique(S.summary.fraction)'; nm = numel(modes);
off = (1:nm) - (nm + 1) / 2; off = 0.18 * off;
ax = nexttile(tl); hold(ax, 'on');
for i = 1:nm
    for j = 1:numel(fr)
        v = S.draws.jaccard(S.draws.mode == modes(i) & S.draws.fraction == fr(j));
        x = j + off(i) + 0.06 * (((1:numel(v))' - 0.5) / numel(v) - 0.5);   % spread the draws evenly
        scatter(ax, x, v, 14, colors(i, :), 'filled', 'MarkerFaceAlpha', 0.6, 'HandleVisibility', AS_lib.ternary(j == 1, 'on', 'off'));
        plot(ax, j + off(i) + [-0.07 0.07], median(v) * [1 1], '-', 'Color', colors(i, :), 'LineWidth', 2, 'HandleVisibility', 'off');
    end
end
set(ax, 'XTick', 1:numel(fr), 'XTickLabel', compose("%g%%", 100 * fr), 'XLim', [0.5 numel(fr) + 0.5], 'YLim', [0 1], ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'Box', 'off');
xlabel(ax, 'genes kept per draw', 'Color', ink2); ylabel(ax, 'Jaccard index with the full-set calls', 'Color', ink2);
legend(ax, replace(modes, "_", " "), 'Location', 'southeast', 'Box', 'off', 'TextColor', ink2);
title(ax, 'Agreement of each draw with the full set', 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
ax2 = nexttile(tl); hold(ax2, 'on');
for i = 1:nm
    s = S.summary(S.summary.mode == modes(i), :);
    plot(ax2, 1:numel(fr), s.share_support_75, '-o', 'Color', colors(i, :), 'MarkerFaceColor', colors(i, :), 'LineWidth', 1.5);
    plot(ax2, 1:numel(fr), s.share_support_100, '--s', 'Color', colors(i, :), 'LineWidth', 1);
end
set(ax2, 'XTick', 1:numel(fr), 'XTickLabel', compose("%g%%", 100 * fr), 'XLim', [0.5 numel(fr) + 0.5], 'YLim', [0 1], ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'Box', 'off');
xlabel(ax2, 'genes kept per draw', 'Color', ink2); ylabel(ax2, 'share of the full-set calls', 'Color', ink2);
legend(ax2, reshape([replace(modes, "_", " ") + ": >= 75% of draws", replace(modes, "_", " ") + ": all draws"]', [], 1), ...
       'Location', 'southeast', 'Box', 'off', 'TextColor', ink2);
title(ax2, 'Calls of the full set made by the draws', 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
title(tl, sprintf('%s + %s + glass%g: random gene subsets', AS_name, gs, thr), 'FontSize', 10, 'Color', ink, 'Interpreter', 'none');
end
