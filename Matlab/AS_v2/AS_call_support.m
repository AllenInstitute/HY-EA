function S = AS_call_support(R0, ref, opt)
% How stable are the calls of a specification across nearby specifications? (see README.md)
% The calls of a reference specification (one gene set, one Glass's delta threshold) are compared with those of
% every specification of a neighborhood: the gene sets in gene_sets x the thresholds in thresholds, with the same
% score, mode, level and other settings. The support of a reference call is the share of the other specifications
% that make the same call (UP or DOWN) for that cell type x contrast.
%
%   R0 = AS_activity("AS_SCT_PCA_F", "cell_original", 0, 'level', "cluster", ...);     % threshold 0, every gene set
%   S  = AS_call_support(R0, struct('gene_set', "rPRG_T_rPRG_H_IEG_Kim", 'threshold', 0.75), 'out_dir', "results/robustness");
%   S  = AS_call_support(folder, struct('gene_set', {"rPRG_T_rPRG_H_dPRG_T", "rPRG_T_dPRG_T"}, 'threshold', {1, 1}));
%
% R0       AS_activity result at threshold 0 (table, result folder or all_results.csv) with every gene set of the
%          neighborhood. The calls at a threshold t are derived from it exactly: a call stays UP (DOWN) when its
%          Glass's delta is > t (< -t) and becomes NS otherwise, since significance does not depend on t.
%          Not for subsampled results (draws > 1): their calls are majorities over draws.
% ref      struct (array) with fields gene_set and threshold: the reference specification(s)
% Options  gene_sets   [] = every gene set in R0
%          thresholds  [0.5 0.75 1] (the reference thresholds are added)
%          contrasts   [] = every contrast in R0
%          out_dir     "" = no files; else <out_dir>/support[_<tag>]/
%          tag, show   show: [] = only when not saving
% S        struct with tables: summary (one row per reference), neighbors (reference x specification: agreement),
%          calls (one row per reference call, with its support), by_contrast, consensus (every cell type x contrast
%          called by any specification, with the share of specifications calling it); specs; settings; fig
% A specification where a test is NT (not testable) counts as not making the call (n_NT reports how often).
% Support rises with the reference threshold (a stricter reference makes fewer, larger calls), so compare
% references at the same threshold, or on the gene-set columns.

arguments
    R0
    ref struct
    opt.gene_sets (1, :) string = strings(1, 0)
    opt.thresholds (1, :) double = [0.5 0.75 1]
    opt.contrasts = []
    opt.out_dir (1, 1) string = ""
    opt.tag (1, 1) string = ""
    opt.show {mustBeScalarOrEmpty, mustBeNumericOrLogical} = []
end

D = AS_lib.design();
[R, S0] = load_result(R0);
mode = string(S0.mode); AS_name = string(S0.AS_name);
k = D.score_aliases(:, 1) == AS_name; if any(k), AS_name = D.score_aliases(k, 2); end
if S0.threshold > min([opt.thresholds, [ref.threshold]])
    error('R0 was computed at threshold %g; calls at lower thresholds cannot be derived (run AS_activity at threshold 0)', S0.threshold);
end
if S0.subsample.draws > 1
    error('R0 combines %d subsampled draws; calls at other thresholds cannot be derived from it (run AS_activity without subsampling)', S0.subsample.draws);
end
is_rank = mode == "cell_original" && ismember(AS_name, D.rank_scores);
if is_rank, warning('%s in cell_original has no effect-size cutoff: the calls are the same at every threshold', AS_name); end
gs = opt.gene_sets; if isempty(gs), gs = unique(R.gene_set, 'stable')'; end
gs = union(gs, string([ref.gene_set]), 'stable');             % the reference gene sets are always in the neighborhood
pq = AS_lib.ternary(string(S0.stat) == "FDR", 'q', 'p');          % the column the calls were made on
miss = setdiff([gs, string([ref.gene_set])], unique(R.gene_set)');
if ~isempty(miss), error('Gene sets not in R0: %s', strjoin(miss, ', ')); end
if ~isempty(opt.contrasts), R = R(ismember(R.contrast_i, AS_lib.parse_contrasts(opt.contrasts, D)), :); end
R = R(ismember(R.gene_set, gs), :);
thr = unique([opt.thresholds, [ref.threshold]]);

% Tests (cell type x contrast) x specifications (gene set x threshold): derived calls; "" = not in that gene set
[tk, ia, it] = unique(R.unit + "|" + R.contrast_i, 'stable');
T = R(ia, {'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast'});
[G, Tg] = ndgrid(gs, thr); spec = table(G(:), Tg(:), 'VariableNames', {'gene_set', 'threshold'});
spec.label = spec.gene_set + " > " + compose("%g", spec.threshold); nS = height(spec); nT = numel(tk);
[~, ig] = ismember(R.gene_set, gs);
E = nan(nT, numel(gs)); C0 = strings(nT, numel(gs)); Q = nan(nT, numel(gs));
E(sub2ind(size(E), it, ig)) = R.effect; C0(sub2ind(size(C0), it, ig)) = R.call;
Q(sub2ind(size(Q), it, ig)) = R.(pq);
C = strings(nT, nS);
for s = 1:nS
    g = find(gs == spec.gene_set(s)); c = C0(:, g); e = E(:, g); t = spec.threshold(s);
    if ~is_rank, c(c == "UP" & ~(e > t)) = "NS"; c(c == "DOWN" & ~(e < -t)) = "NS"; end
    c(c == "") = "NT"; C(:, s) = c;
end
sig = C == "UP" | C == "DOWN"; nt = C == "NT";

% Per reference
[summary, neighbors, calls, by_con] = deal(table()); figs = gobjects(0);
show = opt.show; if isempty(show), show = strlength(opt.out_dir) == 0; end
for r = 1:numel(ref)
    r_gs = string(ref(r).gene_set); r_t = ref(r).threshold;
    s0 = find(spec.gene_set == r_gs & abs(spec.threshold - r_t) < 1e-9);
    lab = AS_name + " + " + r_gs + " + glass" + compose("%g", r_t);
    others = setdiff(1:nS, s0);
    ax_gs  = others(spec.gene_set(others) ~= r_gs & abs(spec.threshold(others) - r_t) < 1e-9);   % other gene sets, same threshold
    ax_thr = others(spec.gene_set(others) == r_gs);                                               % same gene set, other thresholds
    a = C(:, s0); sa = sig(:, s0);
    % Agreement of every specification with the reference
    for s = others
        b = C(:, s); sb = sig(:, s); both = ~nt(:, s0) & ~nt(:, s);
        n_same = sum(sa & a == b); agr = mean(a(both) == b(both));
        pe = sum(arrayfun(@(v) mean(a(both) == v) * mean(b(both) == v), ["UP", "DOWN", "NS"])); kap = NaN;
        if any(both) && pe < 1, kap = (agr - pe) / (1 - pe); end
        axis_lab = AS_lib.ternary(spec.gene_set(s) == r_gs, "threshold", AS_lib.ternary(abs(spec.threshold(s) - r_t) < 1e-9, "gene set", "both"));
        neighbors = [neighbors; table(r, lab, spec.gene_set(s), spec.threshold(s), axis_lab, sum(sa), sum(sb), n_same, ...
                     sum(sa & sb & a ~= b), sum(sa & nt(:, s)), n_same / max(sum(sa), 1), n_same / max(sum(sb), 1), ...
                     n_same / max(sum(sa | sb), 1), kap, ...
                     'VariableNames', {'ref', 'reference', 'gene_set', 'threshold', 'varied', 'n_calls_ref', 'n_calls', 'n_same', ...
                     'n_opposite', 'n_ref_calls_NT', 'recall', 'precision', 'jaccard', 'kappa'})]; %#ok<AGROW>
    end
    % Support of every reference call
    i = find(sa); same = C(i, :) == a(i);
    sup = @(cols) AS_lib.ternary(isempty(cols), nan(numel(i), 1), mean(same(:, cols), 2));
    eg = E(i, :); g0 = find(gs == r_gs);
    Tc = [table(repmat(r, numel(i), 1), repmat(lab, numel(i), 1), 'VariableNames', {'ref', 'reference'}), T(i, :), ...
          table(a(i), E(i, g0), Q(i, g0), sup(others), sup(ax_gs), sup(ax_thr), sum(nt(i, others), 2), ...
                min(eg, [], 2), max(eg, [], 2), ...
                'VariableNames', {'call', 'effect', pq, 'support', 'support_gene_sets', ...
                'support_thresholds', 'n_NT', 'effect_min_gene_sets', 'effect_max_gene_sets'})];
    calls = [calls; Tc]; %#ok<AGROW>
    v = Tc.support; vg = Tc.support_gene_sets;
    on = @(f, ax) mean(neighbors.(f)(neighbors.ref == r & neighbors.varied == ax));
    summary = [summary; table(r, lab, mode, sum(sa), sum(a == "UP"), sum(a == "DOWN"), numel(others), median(v), ...
               mean(v >= 0.5), mean(v >= 0.75), mean(v >= 0.9), mean(v == 1), median(vg), mean(vg >= 0.75), ...
               on("recall", "gene set"), on("precision", "gene set"), on("jaccard", "gene set"), ...
               on("recall", "threshold"), on("precision", "threshold"), on("jaccard", "threshold"), ...
               'VariableNames', {'ref', 'reference', 'mode', 'n_calls', 'n_UP', 'n_DOWN', 'n_other_specs', 'support_median', ...
               'share_support_50', 'share_support_75', 'share_support_90', 'share_support_100', 'support_gene_sets_median', ...
               'share_support_gene_sets_75', 'recall_mean_gene_sets', 'precision_mean_gene_sets', 'jaccard_mean_gene_sets', ...
               'recall_mean_thresholds', 'precision_mean_thresholds', 'jaccard_mean_thresholds'})]; %#ok<AGROW>
    for j = unique(Tc.contrast_i)'
        q = Tc.contrast_i == j;
        by_con = [by_con; table(r, lab, j, Tc.contrast(find(q, 1)), sum(q), median(Tc.support(q)), mean(Tc.support(q) >= 0.75), ...
                  'VariableNames', {'ref', 'reference', 'contrast_i', 'contrast', 'n_calls', 'support_median', 'share_support_75'})]; %#ok<AGROW>
    end
    figs(r) = support_figure(neighbors(neighbors.ref == r, :), Tc, gs, thr, r_gs, r_t, lab, S0, show);
end

% Consensus: every test called by any specification
any_sig = any(sig, 2); nU = sum(C == "UP", 2); nD = sum(C == "DOWN", 2);
cons = [T(any_sig, :), table(nU(any_sig) / nS, nD(any_sig) / nS, 'VariableNames', {'share_UP', 'share_DOWN'})];
for r = 1:numel(ref)
    s0 = find(spec.gene_set == string(ref(r).gene_set) & abs(spec.threshold - ref(r).threshold) < 1e-9);
    cons.("call_ref_" + r) = C(any_sig, s0);
end

S = struct('summary', summary, 'neighbors', neighbors, 'calls', calls, 'by_contrast', by_con, 'consensus', cons, ...
           'specs', spec, 'settings', S0, 'fig', figs);
if strlength(opt.out_dir) > 0
    od = fullfile(opt.out_dir, "support" + AS_lib.ternary(strlength(opt.tag) > 0, "_" + opt.tag, ""));
    if ~isfolder(od), mkdir(od); end
    for f = ["summary", "neighbors", "calls", "by_contrast", "consensus"], writetable(S.(f), fullfile(od, f + ".csv")); end
    for r = 1:numel(figs)
        fn = fullfile(od, sprintf('support_ref%d', r));
        exportgraphics(figs(r), fn + ".png", 'Resolution', 200); exportgraphics(figs(r), fn + ".pdf", 'ContentType', 'vector');
    end
    if ~show, close(figs); S.fig = []; end
    fprintf('Tables and figures in %s\n', od);
end
for r = 1:height(summary)
    jt = ""; if ~isnan(summary.jaccard_mean_thresholds(r)), jt = sprintf(', %.2f across thresholds', summary.jaccard_mean_thresholds(r)); end
    fprintf('%s (%s): %d calls; support median %.2f, >= 0.75 for %.0f%% (gene sets only: %.0f%%); mean Jaccard %.2f across gene sets%s\n', ...
            summary.reference(r), mode, summary.n_calls(r), summary.support_median(r), 100 * summary.share_support_75(r), ...
            100 * summary.share_support_gene_sets_75(r), summary.jaccard_mean_gene_sets(r), jt);
end
end

%% ------------------------------------------------------------------------------------------
function [R, S] = load_result(x)
% AS_activity table, or all_results.csv (or its folder) with settings.json next to it
if istable(x)
    R = x; S = R.Properties.UserData;
else
    f = string(x); if isfolder(f), f = fullfile(f, "all_results.csv"); end
    if ~isfile(f), error('Not found: %s', f); end
    js = fullfile(fileparts(f), "settings.json"); if ~isfile(js), error('No settings.json next to %s', f); end
    o = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    o = setvartype(o, cellstr(intersect(["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], string(o.VariableNames))), 'string');
    R = readtable(f, o); S = jsondecode(fileread(js));
end
need = ["gene_set", "unit", "cluster_id", "unit_label", "supertype", "contrast_i", "contrast", "effect", "p", "q", "call"];
miss = setdiff(need, string(R.Properties.VariableNames));
if ~isempty(miss), error('R0 lacks columns %s (not an AS_activity result?)', strjoin(miss, ', ')); end
if ~isstruct(S) || ~all(isfield(S, ["mode", "AS_name", "threshold", "level"])), error('R0 has no AS_activity settings'); end
for v = ["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], R.(v) = string(R.(v)); end
end

function fig = support_figure(N, Tc, gs, thr, r_gs, r_t, lab, S0, show)
% Left: share of the reference calls made by every specification (gene set x threshold); right: support histogram
ink = [0.2 0.2 0.2]; ink2 = [0.4 0.4 0.4];
fig = figure('Color', [252 252 251] / 255, 'Position', [60 60 1250 560], 'Visible', AS_lib.ternary(show, 'on', 'off'));
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); M = nan(numel(gs), numel(thr)); P = M;
for k = 1:height(N)
    [~, i] = ismember(N.gene_set(k), gs); [~, j] = min(abs(thr - N.threshold(k))); M(i, j) = N.recall(k); P(i, j) = N.precision(k);
end
[~, i0] = ismember(r_gs, gs); [~, j0] = min(abs(thr - r_t)); M(i0, j0) = 1; P(i0, j0) = 1;
imagesc(ax, M, [0 1]); colormap(ax, [linspace(0.96, 0.85, 256)', linspace(0.95, 0.33, 256)', linspace(0.94, 0.31, 256)']);
for i = 1:numel(gs)
    for j = 1:numel(thr)
        txt = AS_lib.ternary(i == i0 && j == j0, "reference", sprintf('%.2f\n(%.2f)', M(i, j), P(i, j)));
        text(ax, j, i, txt, 'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', AS_lib.ternary(M(i, j) > 0.7, [1 1 1], ink));
    end
end
rectangle(ax, 'Position', [j0 - 0.5, i0 - 0.5, 1, 1], 'EdgeColor', ink, 'LineWidth', 2);
set(ax, 'XTick', 1:numel(thr), 'XTickLabel', compose("> %g", thr), 'YTick', 1:numel(gs), 'YTickLabel', gs, ...
    'TickLabelInterpreter', 'none', 'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0]);
xlabel(ax, "Glass's delta threshold", 'Color', ink2); cb = colorbar(ax); cb.Label.String = 'share of the reference calls also made'; cb.Color = ink2;
title(ax, 'Reference calls made by each specification (in brackets: share of its calls that the reference makes)', ...
      'FontSize', 9, 'FontWeight', 'normal', 'Color', ink, 'Interpreter', 'none');
ax2 = nexttile(tl); edges = 0:0.1:1;
h = histcounts(Tc.support, [edges(1:end - 1), 1 + eps]);
bar(ax2, edges(1:end - 1) + 0.05, h, 1, 'FaceColor', [0.85 0.33 0.31], 'EdgeColor', 'w');
xline(ax2, 0.75, '--', 'Color', ink2); xlim(ax2, [0 1]);
xlabel(ax2, sprintf('support: share of the other %d specifications making the same call', numel(gs) * numel(thr) - 1), 'Color', ink2);
ylabel(ax2, 'reference calls (cell type x contrast)', 'Color', ink2); set(ax2, 'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'Box', 'off');
title(ax2, sprintf('%d calls; median support %.2f; %.0f%% with support >= 0.75', height(Tc), median(Tc.support), 100 * mean(Tc.support >= 0.75)), ...
      'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
title(tl, sprintf('%s, %s, %s level: stability of the calls across %d gene sets x %d thresholds', lab, string(S0.mode), string(S0.level), ...
      numel(gs), numel(thr)), 'FontSize', 10, 'Color', ink, 'Interpreter', 'none');
end
