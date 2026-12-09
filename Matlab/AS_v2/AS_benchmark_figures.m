function AS_benchmark_figures(out_dir, modes, fig_dir, thr)
% Figures and per-reference-case tables of an AS_benchmark run (folder with AS_benchmark_results.mat).
%   AS_benchmark_figures(out_dir)                    every mode at its primary threshold, written to out_dir
%   AS_benchmark_figures(out_dir, "animal_ttest")    one mode
%   AS_benchmark_figures(out_dir, [], fig_dir)       written to fig_dir
%   AS_benchmark_figures(out_dir, [], [], thr)       thr: a number or vector (every mode), "all" (every threshold),
%                                                    or a struct per mode, e.g. struct('cell_original', 0.5, 'animal_ttest', "all")
% Modes, struct fields and thresholds must exist in the results (checked before anything is written).
% Files per mode (<sfx> = "_thr<value>", also at the primary threshold):
%   AS_benchmark_heatmap_<mode><sfx>.png/.pdf     F1 (and AUROC) per gene set x score
%   AS_benchmark_reference_<mode><sfx>.png/.pdf   outcome per reference case x gene set/score
%   reference_matrix_<mode><sfx>.csv, reference_summary_<mode><sfx>.csv
%   AS_benchmark_by_score_<mode>.png/.pdf         F1 per gene set x threshold, one panel per score
% Box = best combination; bold = best or tied with best.
arguments
    out_dir {mustBeTextScalar}
    modes string = []
    fig_dir string = []
    thr = []
end
if isempty(fig_dir) || strlength(fig_dir) == 0, fig_dir = string(out_dir); end
S = load(fullfile(out_dir, 'AS_benchmark_results.mat'), 'metrics', 'calls', 'settings', 'IEG_name');
M = S.metrics; C = S.calls; IEG_name = S.IEG_name;
avail = unique(M.mode, 'stable')';
if isempty(modes), modes = avail; end
modes = modes(:)'; bad = setdiff(modes, avail);
if isstruct(thr), bad = [bad, setdiff(string(fieldnames(thr))', avail)]; end
if ~isempty(bad), error('No results for mode(s) %s in %s (available: %s)', strjoin(bad, ', '), out_dir, strjoin(avail, ', ')); end
[AS_name, ia] = unique(M.score, 'stable'); AS_name = AS_name';
AS_disp = M.score_label(ia)'; AS_supervised = M.supervised(ia)';
AP = ["Anterior", "Posterior", "All"]; ap = AP(S.settings.ind_AP) + " cells";     % own title line
if S.settings.subsample.rule ~= "none"
    ap = ap + ", subsampled per replicate: " + S.settings.subsample.label + "; calls = majority of the draws";
end
ts = cell(size(modes));                                % thresholds per mode, checked before drawing
for i = 1:numel(modes)
    Mm = M(M.mode == modes(i), :);
    ts{i} = pick_thresholds(thr, modes(i), unique(Mm.threshold)', Mm.threshold(find(Mm.primary, 1)));
end
if ~isfolder(fig_dir), mkdir(fig_dir); end
for i = 1:numel(modes)
    m = modes(i); Mm = M(M.mode == m, :);
    for t = ts{i}
        sfx = "_thr" + compose('%g', t);
        plot_overall(Mm, m, t, IEG_name, AS_name, AS_disp, AS_supervised, ap, fullfile(fig_dir, "AS_benchmark_heatmap_" + m + sfx));
        reference_cases(C(C.mode == m & abs(C.threshold - t) < 1e-9, :), Mm(Mm.threshold == t, :), m, t, IEG_name, AS_name, ...
                        AS_disp, AS_supervised, ap, fig_dir, sfx);
    end
    plot_by_score(Mm, m, IEG_name, AS_name, AS_disp, AS_supervised, ap, fullfile(fig_dir, "AS_benchmark_by_score_" + m));
end
fprintf('Figures and tables in %s\n', fig_dir);
end

%% ------------------------------------------------------------------------------------------
function ts = pick_thresholds(thr, m, grid, primary)
% Thresholds of mode m to draw: [] = primary, "all", numbers, or a struct with a field per mode
if isstruct(thr), if isfield(thr, m), thr = thr.(m); else, thr = []; end, end
if isempty(thr), ts = primary; return; end
if (isstring(thr) || ischar(thr)) && strcmpi(thr, "all"), ts = grid; return; end
if ~isnumeric(thr), error('thr must be [], "all", numbers, or a struct of these per mode'); end
ts = zeros(1, numel(thr));
for i = 1:numel(thr)
    k = find(abs(grid - thr(i)) < 1e-9, 1);
    if isempty(k), error('%s: no results at threshold %g (available: %s)', m, thr(i), strjoin(compose('%g', grid), ', ')); end
    ts(i) = grid(k);
end
end

function plot_overall(Mm, mode, t, IEG_name, AS_name, AS_disp, AS_supervised, ap, fname)
% F1 and AUROC (when available) per gene set x score at threshold t
P = Mm(Mm.threshold == t, :);
[F, A, CNT, TIE, BEST] = grid_values(P, IEG_name, AS_name);
has_auc = any(~isnan(A(:)));
fig = new_figure([100 100 AS_lib.ternary(has_auc, 1600, 1100) 720]);
tl = tiledlayout(fig, 1, 1 + has_auc, 'TileSpacing', 'compact', 'Padding', 'compact');
draw_grid(nexttile(tl), F, CNT, TIE, P.baseline_F1(1), AS_supervised, IEG_name, AS_disp, true, true, ...
          sprintf('F1 with TP, FN (activations) and FP, TN (non-activations); white = all-UP baseline %.2f', P.baseline_F1(1)), BEST);
if has_auc
    draw_grid(nexttile(tl), A, [], false(size(A)), 0.5, AS_supervised, IEG_name, AS_disp, false, true, 'AUROC (threshold-free); white = 0.5 (chance)');
end
title(tl, {sprintf('%s, %s%s; %d reference cases (%d activations, %d non-activations)', mode_label(mode), thr_text(Mm, t), ...
           AS_lib.ternary(P.primary(1), " (primary)", ""), P.n_rows(1), P.TP(1) + P.FN(1), P.FP(1) + P.TN(1)), ap, ...
           'box = best (ties broken by MCC, then AUROC); bold = best or tied with best (paired bootstrap)'}, 'FontSize', 10, 'Color', ink(2));
save_figure(fig, fname);
end

function plot_by_score(Mm, mode, IEG_name, AS_name, AS_disp, AS_supervised, ap, fname)
% One panel per score: F1 for gene set (rows) x threshold (columns)
thr = unique(Mm.threshold)'; nT = numel(thr); nG = numel(IEG_name); nS = numel(AS_name);
base = Mm.baseline_F1(1); primary = Mm.threshold(find(Mm.primary, 1));
is_rank = ismember(AS_name, AS_lib.design().rank_scores);
xlab = "columns t: " + regexprep(thr_text(Mm, primary), ['(.*)' regexptranslate('escape', char(compose('%g', primary)))], '$1t') + ...
       "; bold = primary";                                  % rule text with the threshold as t
fig = new_figure([100 100 1700 1150]);
tl = tiledlayout(fig, 2, ceil(nS / 2), 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:nS
    F = nan(nG, nT); CNT = nan(nG, nT, 4); TIE = false(nG, nT); BEST = false(nG, nT);
    for t = 1:nT
        [Fg, ~, Cg, TIEg, BESTg] = grid_values(Mm(Mm.threshold == thr(t), :), IEG_name, AS_name);
        F(:, t) = Fg(:, s); CNT(:, t, :) = Cg(:, s, :); TIE(:, t) = TIEg(:, s); BEST(:, t) = BESTg(:, s);
    end
    ax = nexttile(tl);
    xl = compose("%g", thr); xl(thr == primary) = "\bf" + xl(thr == primary);
    sub = ""; if AS_supervised(s), sub = " (supervised, not ranked)"; end
    if mode == "cell_original" && is_rank(s), sub = " (no effect-size threshold in the previous rules)"; end
    draw_grid(ax, F, CNT, TIE & ~AS_supervised(s), base, false(1, nT), IEG_name, xl, mod(s - 1, ceil(nS / 2)) == 0, ...
              false, AS_disp(s) + sub, BEST);
    xlabel(ax, xlab, 'Color', ink(2), 'FontSize', 8);
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Color = ink(2);
title(tl, {sprintf('%s: F1 per gene set and threshold; %d reference cases (%d activations, %d non-activations)', ...
           mode_label(mode), Mm.n_rows(1), Mm.TP(1) + Mm.FN(1), Mm.FP(1) + Mm.TN(1)), ap, ...
           sprintf(['cells: F1, then TP / FN (activations) and FP / TN (non-activations); white = all-UP baseline %.2f; ' ...
                    'box = best and bold = best or tied with best at that threshold'], base)}, 'FontSize', 10, 'Color', ink(2));
save_figure(fig, fname);
end

function reference_cases(Cm, P, mode, thr, IEG_name, AS_name, AS_disp, AS_supervised, ap, fig_dir, sfx)
% Outcome of every reference case for every gene set x score at threshold thr (figure and two tables)
nG = numel(IEG_name); nS = numel(AS_name);
[~, i1] = unique(Cm.ref_row); refs = Cm(i1, {'ref_row', 'ref_no', 'contrast', 'supertype', 'clusters', 'effect'});
refs.clusters = fillmissing(refs.clusters, 'constant', "");
refs.clusters(ismember(upper(strtrim(refs.clusters)), ["NA", "NAN"])) = "";   % supertype-level rows
refs = sortrows(refs, {'effect', 'contrast', 'ref_row'}, {'descend', 'ascend', 'ascend'});
nR = height(refs);
cats = ["TP", "FN", "FP", "TN", "NA", "NT"];
O = strings(nR, nG * nS); K = zeros(nR, nG * nS); col_name = strings(1, nG * nS);
for s = 1:nS
    for g = 1:nG
        c = (s - 1) * nG + g;
        col_name(c) = AS_name(s) + "__" + IEG_name(g);
        x = Cm(Cm.score == AS_name(s) & Cm.gene_set == IEG_name(g), :);
        [~, k] = ismember(refs.ref_row, x.ref_row);
        o = x.outcome(k); o(x.call(k) == "NA") = "NA";
        O(:, c) = o; [~, K(:, c)] = ismember(o, cats);
    end
end
writetable([refs, array2table(O, 'VariableNames', cellstr(col_name))], fullfile(fig_dir, "reference_matrix_" + mode + sfx + ".csv"));
Ts = refs;
for s = 1:nS, Ts.("n_UP_" + AS_name(s)) = sum(ismember(O(:, (s - 1) * nG + (1:nG)), ["TP", "FP"]), 2); end
Ts.n_UP_unsupervised = sum(ismember(O(:, repelem(~AS_supervised, nG)), ["TP", "FP"]), 2);
Ts.n_combinations_unsupervised = repmat(nG * sum(~AS_supervised), nR, 1);
writetable(Ts, fullfile(fig_dir, "reference_summary_" + mode + sfx + ".csv"));

% Figure: rows = reference cases (activations first), columns = scores x gene sets
cmap = [42 120 214; 246 179 146; 235 104 52; 183 211 246; 225 224 217; 195 194 183] / 255;  % TP FN FP TN NA NT
H = 245 + 22 * nR;                                         % fixed margins: 92 px for the title, 120 px below
fig = new_figure([100 100 1900 H]);
ax = axes(fig, 'Position', [0.30, 120 / H, 0.62, 22 * (nR + 1.5) / H]);
imagesc(ax, K, [0.5, numel(cats) + 0.5]); colormap(ax, cmap); hold(ax, 'on');
for r = 1:nR
    for c = 1:nG * nS
        if K(r, c) == 0, continue; end
        text(ax, c, r, cats(K(r, c)), 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', text_color(cmap(K(r, c), :)));
    end
end
for s = 1:nS - 1, xline(ax, s * nG + 0.5, 'Color', [252 252 251] / 255, 'LineWidth', 3); end
n_pos = sum(refs.effect == 1);
if n_pos > 0 && n_pos < nR, yline(ax, n_pos + 0.5, 'Color', [252 252 251] / 255, 'LineWidth', 3); end
for s = 1:nS
    text(ax, (s - 1) * nG + (nG + 1) / 2, -0.4, replace(AS_disp(s), "_", "\_") + AS_lib.ternary(AS_supervised(s), " *", ""), ...
         'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', ink(1));
end
short = replace(replace(IEG_name, ["rPRG_T", "rPRG_H", "IEG_Kim", "dPRG_T"], ["T", "H", "K", "dT"]), "_", "+");
cl = refs.clusters; cl(cl == "") = "supertype";
act = repmat("  [no act]", nR, 1); act(refs.effect == 1) = "  [act]";
row_lab = "#" + refs.ref_row + "  " + refs.contrast + "  |  " + refs.supertype + "  |  " + cl + act;
set(ax, 'XTick', 1:nG * nS, 'XTickLabel', repmat(short, 1, nS), 'YTick', 1:nR, 'YTickLabel', replace(row_lab, "_", "\_"), ...
    'TickLength', [0 0], 'FontSize', 7, 'XColor', ink(2), 'YColor', ink(2), 'XAxisLocation', 'bottom');
xtickangle(ax, 90); xlim(ax, [0.5, nG * nS + 0.5]); ylim(ax, [-1, nR + 0.5]);
for r = 1:nR                                               % right margin: unsupervised combinations called UP
    text(ax, nG * nS + 1, r, sprintf('%d/%d UP', Ts.n_UP_unsupervised(r), Ts.n_combinations_unsupervised(r)), 'FontSize', 7, 'Color', ink(2));
end
title(ax, {sprintf('%s, %s: outcome per reference case', mode_label(mode), thr_text(P, thr)), ap, ...
           ['Blue = correct (TP, TN), orange = error (FP, FN); dark = UP called, light = not called; ' ...
            'grey = NA (score not computed) or NT (not testable); * supervised']}, 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink(1));
annotation(fig, 'textbox', [0.20 0 0.72 24 / H], 'String', "Gene sets: " + strjoin(short + " = " + IEG_name, ";  "), ...
           'EdgeColor', 'none', 'FontSize', 7, 'Color', ink(2), 'Interpreter', 'none', 'HorizontalAlignment', 'center');
save_figure(fig, fullfile(fig_dir, "AS_benchmark_reference_" + mode + sfx));
end

%% ------------------------------------------------------------------------------------------
function [F, A, CNT, TIE, BEST] = grid_values(P, IEG_name, AS_name)
% F1, AUROC, counts (:, :, 1:4 = TP, FN, FP, TN) and best / tied-or-best flags per gene set x score
nG = numel(IEG_name); nS = numel(AS_name);
[F, A] = deal(nan(nG, nS)); CNT = nan(nG, nS, 4); TIE = false(nG, nS); BEST = false(nG, nS);
for g = 1:nG
    for s = 1:nS
        k = find(P.gene_set == IEG_name(g) & P.score == AS_name(s), 1);
        if isempty(k), continue; end
        F(g, s) = P.F1(k); A(g, s) = P.AUROC(k);
        CNT(g, s, :) = [P.TP(k), P.FN(k), P.FP(k), P.TN(k)];
        TIE(g, s) = P.tied_with_best(k) | P.best(k); BEST(g, s) = P.best(k);
    end
end
end

function draw_grid(ax, M, CNT, BOLD, center, grey_cols, ylab, xlab, show_y, show_cb, ttl, BOX)
% Heatmap on a 0-1 scale (white at center); grey_cols = columns not ranked; BOX = cells outlined
if nargin < 12, BOX = false(size(M)); end
cmap = diverging_map(center); [nr, nc] = size(M);
imagesc(ax, M, [0 1]); colormap(ax, cmap); hold(ax, 'on');
if show_cb, cb = colorbar(ax); cb.Color = ink(2); end
for c = find(grey_cols)
    rectangle(ax, 'Position', [c - 0.5, 0.5, 1, nr], 'FaceColor', [225 224 217] / 255, 'EdgeColor', 'none');
end
for r = 1:nr
    for c = 1:nc
        if isnan(M(r, c)), continue; end
        if isempty(CNT), txt = sprintf('%.2f', M(r, c));
        else, txt = sprintf('%.2f\nTP %d  FN %d\nFP %d  TN %d', M(r, c), CNT(r, c, 1), CNT(r, c, 2), CNT(r, c, 3), CNT(r, c, 4)); end
        if grey_cols(c), col = ink(2);
        else, col = text_color(cmap(min(size(cmap, 1), max(1, round(M(r, c) * (size(cmap, 1) - 1)) + 1)), :)); end
        text(ax, c, r, txt, 'HorizontalAlignment', 'center', 'FontSize', AS_lib.ternary(isempty(CNT), 8, 7), 'Color', col, ...
             'FontWeight', AS_lib.ternary(BOLD(r, c) && ~grey_cols(c), 'bold', 'normal'));
    end
end
[br, bc] = find(BOX);
for i = 1:numel(br)
    rectangle(ax, 'Position', [bc(i) - 0.48, br(i) - 0.48, 0.96, 0.96], 'EdgeColor', ink(1), 'LineWidth', 2);
end
xl = replace(string(xlab), "_", "\_"); xl(grey_cols) = xl(grey_cols) + " (supervised)";   % tick labels use TeX (e.g. "PCA (all_SCT)")
set(ax, 'XTick', 1:nc, 'XTickLabel', xl, 'YTick', 1:nr, 'TickLength', [0 0], 'FontSize', 8, ...
    'XColor', ink(2), 'YColor', ink(2), 'YDir', 'reverse');
if show_y, set(ax, 'YTickLabel', replace(string(ylab), "_", "\_")); else, set(ax, 'YTickLabel', []); end
xlim(ax, [0.5, nc + 0.5]); ylim(ax, [0.5, nr + 0.5]);
if nc > 4, xtickangle(ax, 30); end
title(ax, ttl, 'FontWeight', 'normal', 'Color', ink(1), 'FontSize', 9, 'Interpreter', 'none');
end

function t = thr_text(M, thr)
% Rule text of a threshold (metrics 'rule' column), e.g. "raw p < 0.05, Glass's delta > 0.75"
t = string(M.rule(find(abs(M.threshold - thr) < 1e-9, 1)));
end

function l = mode_label(mode)
switch mode
    case "cell_original", l = "cell original";             % the rule text says "(previous rules)"
    case "animal_ttest",  l = "animal t-test";
    otherwise,            l = replace(mode, "_", " ");
end
end

function fig = new_figure(pos)
fig = figure('Visible', 'off', 'Color', [252 252 251] / 255, 'Position', pos);
end

function save_figure(fig, fname)
exportgraphics(fig, fname + ".png", 'Resolution', 200);
exportgraphics(fig, fname + ".pdf", 'ContentType', 'vector');
close(fig);
end

function c = ink(level)
c = [11 11 11; 82 81 78] / 255; c = c(level, :);
end

function c = text_color(bg)
% white text on dark backgrounds, ink otherwise
c = AS_lib.ternary(0.2126 * bg(1) + 0.7152 * bg(2) + 0.0722 * bg(3) < 0.5, [1 1 1], ink(1));
end

function c = diverging_map(center)
% Blue (below) - neutral (at center) - red (above) on a 0-1 scale
lo = [42 120 214] / 255; mid = [240 239 236] / 255; hi = [227 73 72] / 255; n = 256;
k = min(n - 2, max(2, round(center * n)));
c = [interp1([0 1], [lo; mid], linspace(0, 1, k)); interp1([0 1], [mid; hi], linspace(0, 1, n - k + 1))];
c(k, :) = [];
end
