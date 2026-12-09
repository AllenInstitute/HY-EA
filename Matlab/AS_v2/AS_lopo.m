function L = AS_lopo(bench_dir, opt)
% Nested cross-validation of the benchmark's choice of specification (see README.md).
% For each held-out fold (a paradigm, or one reference row), the specification with the highest F1 is chosen on
% the reference rows of the other folds, as AS_benchmark chooses it (unsupervised scores; ties broken by MCC, then
% AUROC), and scored on the held-out rows. The held-out outcomes are pooled over the folds, which estimates the F1
% of the whole selection procedure without scoring a choice on the rows it was chosen on.
%
%   L = AS_lopo(bench_dir);                                    % leave one paradigm out, every mode
%   L = AS_lopo(bench_dir, 'folds', "row");                    % leave one reference row out
%   L = AS_lopo(bench_dir, 'fixed', struct('gene_set', {"rPRG_T_rPRG_H_IEG_Kim", "rPRG_T_rPRG_H_dPRG_T"}, ...
%               'score', {"AS_SCT_PCA_F", "AS_PCA_all"}, 'threshold', {0.75, 1}), 'out_dir', "results/robustness");
%   L = AS_lopo(bench_dir, 'select_mode', "cell_original", 'tie_break', "stringent");   % choose on the cell-level
%               % benchmark (highest F1, then the most stringent cutoff), score every mode on the held-out rows
%
% bench_dir  AS_benchmark output folder (calls_<mode>.csv); score names from before activity_score.R v3 are read
%            with the v3 names (AS_noSCT_PCA = AS_PCA_F, AS_SCT_PCA = AS_SCT_PCA_F)
% Options    modes                   [] = every mode in the folder (the modes scored)
%            folds                   "paradigm" (male, female, fear, feeding, maternal) | "row"
%            gene_sets, scores, thresholds   candidate specifications ([] = every unsupervised one in the results)
%            select_mode             "" = each mode is chosen on its own calls; else the mode whose calls choose the
%                                    specification for every mode (training rows: its rows outside the held-out fold)
%            tie_break               "mcc_auroc" (AS_benchmark: F1, then MCC, then AUROC) | "stringent" (F1, then the
%                                    highest threshold); remaining ties are averaged (and the first one reported)
%            fixed                   struct array (gene_set, score, threshold): specifications reported with their
%                                    F1 on all rows, per paradigm, their rank in each training fold, and the F1
%                                    distribution of their neighborhood
%            neighborhood_thresholds [0.5 0.75 1] (with every gene set, same score)
%            out_dir, tag            "" = no files; else <out_dir>/lopo[_<tag>]/
% L          struct: summary (per mode), folds (per mode x fold), selected (specifications chosen in the folds),
%            fixed, neighborhood

arguments
    bench_dir (1, 1) string
    opt.modes (1, :) string = strings(1, 0)
    opt.folds (1, 1) string {mustBeMember(opt.folds, ["paradigm", "row"])} = "paradigm"
    opt.gene_sets (1, :) string = strings(1, 0)
    opt.scores (1, :) string = strings(1, 0)
    opt.thresholds (1, :) double = []
    opt.select_mode (1, 1) string = ""
    opt.tie_break (1, 1) string {mustBeMember(opt.tie_break, ["mcc_auroc", "stringent"])} = "mcc_auroc"
    opt.fixed struct = struct('gene_set', {}, 'score', {}, 'threshold', {})
    opt.neighborhood_thresholds (1, :) double = [0.5 0.75 1]
    opt.out_dir (1, 1) string = ""
    opt.tag (1, 1) string = ""
end

D = AS_lib.design();
modes = opt.modes;
if isempty(modes)
    f = dir(fullfile(bench_dir, "calls_*.csv")); modes = erase(string({f.name}), ["calls_", ".csv"]);
    modes = intersect(D.modes, modes, 'stable');
end
if isempty(modes), error('No calls_<mode>.csv in %s', bench_dir); end
sel = opt.select_mode;
if strlength(sel) > 0 && ~ismember(sel, D.modes), error('select_mode must be "" or one of %s', strjoin(D.modes, ', ')); end
fixed = opt.fixed;
for i = 1:numel(fixed)
    fixed(i).gene_set = string(fixed(i).gene_set); fixed(i).score = alias(string(fixed(i).score), D);
end
[summary, folds, selected, fixed_tab, nbh] = deal(table());
Dm = struct();
for m = unique([modes, sel(strlength(sel) > 0)], 'stable'), Dm.(m) = load_mode(bench_dir, m, opt, D); end

for m = modes
    E = Dm.(m); s = AS_lib.ternary(strlength(sel) > 0, sel, m); Sl = Dm.(s);
    if ~isequal(E.K.label, Sl.K.label), error('%s and %s have different candidate specifications', m, s); end
    K = E.K; P = E.P; eff = E.eff; par = E.par; fold = E.fold; nR = numel(E.rows);
    fprintf('%s: %d evaluable reference rows (%d activations), %d candidate specifications, %d folds (%s)%s\n', ...
            m, nR, sum(eff), height(K), numel(unique(fold)), opt.folds, ...
            AS_lib.ternary(s == m && opt.tie_break == "mcc_auroc", "", "; chosen on " + s + " (" + opt.tie_break + ")"));

    % In-sample: this mode's best F1 (AS_benchmark's choice), and the specifications chosen on all rows of the
    % selection mode, scored on this mode's rows
    [sc_all, met_all] = select_score(P, E.ST, eff, true(nR, 1));
    best_all = find(abs(sc_all - max(sc_all)) < 1e-12);
    [~, ~, ch_all] = choose(Sl, true(numel(Sl.rows), 1), opt.tie_break);
    c_in = mean(cell2mat(arrayfun(@(k) counts(P(:, k), eff), ch_all, 'UniformOutput', false)), 1);

    % Nested: choose on the training folds, score on the held-out fold
    fl = unique(fold, 'stable'); nF = numel(fl);
    [cnt_first, cnt_tie] = deal(zeros(1, 4));                     % TP FP FN TN, pooled
    for f = 1:nF
        te = fold == fl(f); tr = Sl.fold ~= fl(f);
        [sc, met, tied] = choose(Sl, tr, opt.tie_break); k1 = tied(1);
        c1 = counts(P(te, k1), eff(te)); ct = mean(cell2mat(arrayfun(@(k) counts(P(te, k), eff(te)), tied, 'UniformOutput', false)), 1);
        cnt_first = cnt_first + c1; cnt_tie = cnt_tie + ct;
        row = table(m, fl(f), sum(te), sum(eff(te)), sum(~eff(te)), numel(tied), K.label(k1), ...
                    c1(1), c1(2), c1(3), c1(4), ct(1), ct(2), ct(3), ct(4), met.F1(k1), ...
                    'VariableNames', {'mode', 'fold', 'n_rows', 'n_act', 'n_nonact', 'n_tied_best', 'first_best', ...
                    'TP', 'FP', 'FN', 'TN', 'TP_tie_avg', 'FP_tie_avg', 'FN_tie_avg', 'TN_tie_avg', 'train_F1'});
        for i = 1:numel(fixed)                                    % where the fixed specifications rank in training
            k = find_spec(K, fixed(i)); rk = NaN;
            if ~isempty(k), rk = 1 + sum(sc > sc(k) + 1e-12); end
            row.("rank_fixed_" + i) = rk; row.("fixed_" + i + "_tied_best") = ~isempty(k) && ismember(k, tied);
        end
        folds = [folds; row]; %#ok<AGROW>
        selected = [selected; table(repmat(m, numel(tied), 1), repmat(fl(f), numel(tied), 1), K.label(tied), ...
                    'VariableNames', {'mode', 'fold', 'specification'})]; %#ok<AGROW>
    end
    base = 2 * sum(eff) / (2 * sum(eff) + sum(~eff));
    t = table(m, opt.folds, nR, sum(eff), height(K), max(met_all.F1), numel(best_all), f1c(cnt_tie), mccc(cnt_tie), f1c(cnt_first), ...
              mccc(cnt_first), base, cnt_tie(1), cnt_tie(2), cnt_tie(3), cnt_tie(4), s, opt.tie_break, numel(ch_all), ...
              f1c(c_in), mccc(c_in), ...
              'VariableNames', {'mode', 'folds', 'n_rows', 'n_act', 'n_candidates', 'insample_best_F1', 'n_insample_best', ...
              'nested_F1', 'nested_MCC', 'nested_F1_first_of_ties', 'nested_MCC_first_of_ties', 'baseline_F1', ...
              'nested_TP', 'nested_FP', 'nested_FN', 'nested_TN', 'select_mode', 'tie_break', 'n_insample_chosen', ...
              'insample_chosen_F1', 'insample_chosen_MCC'});
    summary = [summary; t]; %#ok<AGROW>
    fprintf('  in-sample best F1 %.3f (%d specifications); nested F1 %.3f (first of ties %.3f); all-UP baseline %.3f\n', ...
            t.insample_best_F1, t.n_insample_best, t.nested_F1, t.nested_F1_first_of_ties, base);
    if s ~= m || opt.tie_break ~= "mcc_auroc"
        fprintf('  chosen on all %s rows: %d specifications, F1 here %.3f (MCC %.3f)\n', s, numel(ch_all), t.insample_chosen_F1, t.insample_chosen_MCC);
    end

    % Fixed specifications: all rows, per paradigm, and their neighborhood
    for i = 1:numel(fixed)
        k = find_spec(K, fixed(i));
        if isempty(k), warning('%s: %s + %s + %g is not among the candidates', m, fixed(i).score, fixed(i).gene_set, fixed(i).threshold); continue; end
        c = counts(P(:, k), eff); r = table(m, i, K.label(k), c(1), c(2), c(3), c(4), met_all.F1(k), met_all.MCC(k), ...
                  1 + sum(met_all.F1 > met_all.F1(k) + 1e-12), ismember(k, best_all), ...
                  'VariableNames', {'mode', 'fixed', 'specification', 'TP', 'FP', 'FN', 'TN', 'F1', 'MCC', 'F1_rank', 'insample_best'});
        for p = unique(D.Paradigm, 'stable')                     % TP/FP/FN/TN per paradigm ("" = no rows)
            q = par == p; r.(p + "_TP_FP_FN_TN") = AS_lib.ternary(any(q), string(sprintf('%d/%d/%d/%d', counts(P(q, k), eff(q)))), "");
        end
        fixed_tab = [fixed_tab; r]; %#ok<AGROW>
        nb = K.score == fixed(i).score & ismember(round(K.threshold, 6), round(opt.neighborhood_thresholds, 6));
        F = met_all.F1(nb);
        nbh = [nbh; table(m, i, K.label(k), sum(nb), min(F), prctile(F, 25), median(F), prctile(F, 75), max(F), ...
               mean(F >= met_all.F1(k) - 1e-12), ...
               'VariableNames', {'mode', 'fixed', 'specification', 'n_specs', 'F1_min', 'F1_q25', 'F1_median', 'F1_q75', ...
               'F1_max', 'share_F1_at_least_fixed'})]; %#ok<AGROW>
    end
end

L = struct('summary', summary, 'folds', folds, 'selected', selected, 'fixed', fixed_tab, 'neighborhood', nbh);
if strlength(opt.out_dir) > 0
    od = fullfile(opt.out_dir, "lopo" + AS_lib.ternary(strlength(opt.tag) > 0, "_" + opt.tag, ""));
    if ~isfolder(od), mkdir(od); end
    for f = ["summary", "folds", "selected", "fixed", "neighborhood"]
        if ~isempty(L.(f)), writetable(L.(f), fullfile(od, f + ".csv")); end
    end
    fprintf('Tables in %s\n', od);
end
end

%% ------------------------------------------------------------------------------------------
function E = load_mode(bench_dir, m, opt, D)
% One mode's evaluable rows (rows, eff, par, fold), candidates (K) and rows x candidates UP calls (P) and row
% statistics (ST)
C = readtable(fullfile(bench_dir, "calls_" + m + ".csv"), 'TextType', 'string');
C.score = alias(C.score, D);
C = C(~ismember(C.score, D.scores(D.supervised)), :);          % the supervised score is never chosen
% Rows: evaluable = not NT for any specification (as in AS_benchmark); fold = paradigm or row
[rows, ~, ir] = unique(C.ref_row);
nt  = accumarray(ir, double(C.outcome == "NT")) > 0;
first = arrayfun(@(r) find(C.ref_row == r, 1), rows);
eff = C.effect(first) == 1; con = C.contrast(first);
[~, j] = ismember(con, D.pair_label); par = D.Paradigm(D.pairs(2, j))';
ev = ~nt; rows = rows(ev); eff = eff(ev); par = par(ev); nR = numel(rows);
fold = AS_lib.ternary(opt.folds == "paradigm", par, "row " + string(rows));
% Candidates (threshold, then score, then gene set order: AS_benchmark breaks remaining ties by the first
% gene set x score of a threshold)
K = unique(C(:, {'gene_set', 'score', 'threshold'}), 'rows');
if ~isempty(opt.gene_sets), K = K(ismember(K.gene_set, opt.gene_sets), :); end
if ~isempty(opt.scores), K = K(ismember(K.score, alias(opt.scores, D)), :); end
if ~isempty(opt.thresholds), K = K(ismember(round(K.threshold, 6), round(opt.thresholds, 6)), :); end
[~, gi] = ismember(K.gene_set, D.gene_sets); [~, si] = ismember(K.score, D.scores);
K = sortrows([K, table(gi, si)], {'threshold', 'si', 'gi'}); K = K(:, {'gene_set', 'score', 'threshold'});
nK = height(K); K.label = K.score + " + " + K.gene_set + " + " + compose("%g", K.threshold);
% Outcomes and row statistics: rows x candidates
key_c = C.gene_set + "|" + C.score + "|" + compose("%.6g", C.threshold);
key_k = K.gene_set + "|" + K.score + "|" + compose("%.6g", K.threshold);
[okk, ck] = ismember(key_c, key_k); [okr, cr] = ismember(C.ref_row, rows); use = okk & okr;
O = strings(nR, nK); ST = nan(nR, nK);
O(sub2ind([nR nK], cr(use), ck(use))) = C.outcome(use);
ST(sub2ind([nR nK], cr(use), ck(use))) = C.row_stat(use);
if any(O(:) == ""), error('%s: some specification x row outcomes are missing in calls_%s.csv', m, m); end
E = struct('rows', rows, 'eff', eff, 'par', par, 'fold', fold, 'K', K, 'P', O == "TP" | O == "FP", 'ST', ST);   % P: UP calls
end

function [sc, M, tied] = choose(S, rows, tie_break)
% The specifications chosen on the given rows of a mode (tied = all those that remain tied)
[sc, M] = select_score(S.P, S.ST, S.eff, rows);
if tie_break == "stringent"                                    % highest F1, then the highest threshold
    tied = find(abs(M.F1 - max(M.F1)) < 1e-12);
    t = S.K.threshold(tied); tied = tied(abs(t - max(t)) < 1e-9);
else
    tied = find(abs(sc - max(sc)) < 1e-12);
end
end

function [sc, M] = select_score(P, ST, y, rows)
% AS_benchmark's choice on the given rows: F1, ties broken by MCC, then AUROC (NaN = 0)
p = P(rows, :); yy = y(rows);
M.F1 = f1_score(p, yy)'; M.MCC = mcc_score(p, yy)'; a = auroc(ST(rows, :), yy)'; a(isnan(a)) = 0;
sc = M.F1 + 1e-6 * M.MCC + 1e-9 * a;
end

function c = counts(pred, y)
c = [sum(pred & y), sum(pred & ~y), sum(~pred & y), sum(~pred & ~y)];      % TP FP FN TN
end

function f = f1c(c), f = 2 * c(1) / max(2 * c(1) + c(2) + c(3), eps); end

function m = mccc(c)
den = sqrt((c(1) + c(2)) * (c(1) + c(3)) * (c(4) + c(2)) * (c(4) + c(3)));
m = AS_lib.ternary(den == 0, 0, (c(1) * c(4) - c(2) * c(3)) / den);
end

% The three metrics below are those of AS_benchmark
function f = f1_score(pred, y)
tp = sum(pred & y, 1); fp = sum(pred & ~y, 1); fn = sum(~pred & y, 1);
f = 2 * tp ./ max(2 * tp + fp + fn, 1);
end

function m = mcc_score(pred, y)
tp = sum(pred & y, 1); fp = sum(pred & ~y, 1); fn = sum(~pred & y, 1); tn = sum(~pred & ~y, 1);
den = sqrt((tp + fp) .* (tp + fn) .* (tn + fp) .* (tn + fn));
m = (tp .* tn - fp .* fn) ./ den; m(den == 0) = 0;
end

function a = auroc(stat, y)
a = nan(1, size(stat, 2)); np = sum(y); nn = sum(~y);
if np == 0 || nn == 0, return; end
for c = 1:size(stat, 2)
    r = tiedrank(stat(:, c));
    a(c) = (sum(r(y)) - np * (np + 1) / 2) / (np * nn);
end
end

function k = find_spec(K, s)
k = find(K.gene_set == s.gene_set & K.score == s.score & abs(K.threshold - s.threshold) < 1e-9, 1);
end

function v = alias(v, D)
for i = 1:size(D.score_aliases, 1), v(v == D.score_aliases(i, 1)) = D.score_aliases(i, 2); end
end
