function R = AS_activity(AS_name, mode, threshold, opt)
% Differential activity scores per cell type x behavior contrast: one score, one mode, one level, every
% gene set (see README.md).
%
%   R = AS_activity("AS_PCA_F", "cell_original");                            % Glass's delta > 0.75, clusters
%   R = AS_activity("AS_PCA_all", "cell_original", 0.5, 'level', "supertype");
%   R = AS_activity("AS_PCA_F", "animal_ttest", 0.75, 'alpha', 0.01, 'gene_sets', "rPRG_T_rPRG_H");
%   for k = 1:4, R = AS_activity("AS_PCA_all", "cell_original", 1, 'roi_d', k); end  % each ROI on its own
%
% AS_name    score column: AS_PCA_all, AS_SCT_PCA_all, AS_PCA_F, AS_SCT_PCA_F, AS_SCT_sPLS, AS_AUCell, AS_UCell
%            (the names before activity_score.R v3, AS_noSCT_PCA and AS_SCT_PCA, are read as AS_PCA_F and AS_SCT_PCA_F)
% mode       "cell_original" | "animal_ttest"
% threshold  Glass's delta cutoff (0.75; not used for AUCell/UCell in cell_original); [] = default
% Options    gene_sets ([] = all 8), level ("cluster" | "supertype"), alpha (significance level: FDR, or raw p
%            with p_adjust "none", the animal_ttest default), p_adjust ("" = BH for cell_original, none for
%            animal_ttest; animal_ttest "BH": over all cell types x family_pairs, "BH_within": within each cell
%            type over the contrasts of the run), contrasts, family_pairs (animal_ttest "BH" family),
%            min_replicates, min_cells_replicate, thr_num_cl/st/b, subsample(_value/_min/_draws/_seed),
%            exclude_ids, exclude_col, ind_AP, roi_d (ROIs to keep: k of "ROI-k", e.g. 2 or [1 3]; [] = all;
%            not with ind_AP), rep_col, type_label, as_dir, meta_file, tax_file, st_file,
%            out_dir, save, plot ("dotplot" | "heatmap" | "both" | "none"), plot_units, plot_contrasts, max_units
% R          one row per gene set x unit x contrast (effect, p, q, call, ...); R.Properties.UserData = settings.
%            save: <out_dir>/<A/P or ROI tag>/<AS_name>/<mode>_<level>_<thr tag><tags>/ with all_results.csv,
%            settings.json, FDR|pvalue(_sig).csv, <effect>(_sig).csv (animal_ttest also animal_d(_sig).csv),
%            call.csv, summary_counts.csv, plots/

arguments
    AS_name (1, 1) string
    mode (1, 1) string
    threshold double = []
    opt.gene_sets (1, :) string = strings(1, 0)
    opt.level (1, 1) string {mustBeMember(opt.level, ["cluster", "supertype"])} = "cluster"
    opt.alpha (1, 1) double {mustBeInRange(opt.alpha, 0, 1, "exclude-lower")} = 0.05
    opt.p_adjust (1, 1) string {mustBeMember(opt.p_adjust, ["", "BH", "BH_within", "none"])} = ""
    opt.contrasts = 1:9
    opt.family_pairs (1, :) double {mustBeInteger, mustBeInRange(opt.family_pairs, 1, 9)} = [1 2 4 5 6 7 8 9]
    opt.rep_col (1, 1) string = "Exp_condition_d"
    opt.type_label (1, 1) string = "rf"
    opt.exclude_ids (:, 1) string = strings(0, 1)
    opt.exclude_col (1, 1) string = "external_donor_name"
    opt.ind_AP (1, 1) double {mustBeMember(opt.ind_AP, [1 2 3])} = 3
    opt.roi_d (1, :) double {mustBeInteger, mustBePositive} = zeros(1, 0)
    opt.min_replicates (1, 1) double {mustBePositive} = 2
    opt.min_cells_replicate (1, 1) double {mustBePositive} = 5
    opt.min_cells (1, 1) double = NaN                    % removed (cell_ranksum only); kept so it is not taken as min_cells_replicate
    opt.thr_num_cl (1, 1) double = 10
    opt.thr_num_st (1, 1) double = 20
    opt.thr_num_b (1, 1) double = 15
    opt.subsample (1, 1) string = "none"
    opt.subsample_value (1, 1) double = NaN
    opt.subsample_min (1, 1) double = 5
    opt.subsample_draws (1, 1) double = 10
    opt.subsample_seed (1, 1) double = 1
    opt.as_dir (1, 1) string = AS_lib.paths().as_dir
    opt.meta_file (1, 1) string = AS_lib.paths().meta_file
    opt.tax_file (1, 1) string = AS_lib.paths().tax_file
    opt.st_file (1, 1) string = AS_lib.paths().st_file     % "" = every supertype
    opt.out_dir (1, 1) string = ""
    opt.save (1, 1) logical = true
    opt.plot (1, 1) string {mustBeMember(opt.plot, ["dotplot", "heatmap", "both", "none"])} = "dotplot"
    opt.plot_units = []
    opt.plot_contrasts = []
    opt.max_units (1, 1) double {mustBePositive, mustBeInteger} = 80
end

%% Settings and checks
if ~isnan(opt.min_cells), error('AS_activity:removedOption', 'min_cells was removed in AS_v2 (only cell_ranksum used it); animal_ttest uses min_cells_replicate'); end
D = AS_lib.design(); P = AS_lib.paths();
k = D.score_aliases(:, 1) == AS_name;                         % a name from before activity_score.R v3
if any(k)
    warning('AS_activity:renamedScore', '%s is called %s since activity_score.R v3; using %s (results in .../%s/...)', ...
            AS_name, D.score_aliases(k, 2), D.score_aliases(k, 2), D.score_aliases(k, 2));
    AS_name = D.score_aliases(k, 2);
end
if ~ismember(AS_name, D.scores), error('Unknown AS_name %s (use %s)', AS_name, strjoin(D.scores, ', ')); end
if ~ismember(mode, D.modes), error('Unknown mode %s (use %s)', mode, strjoin(D.modes, ', ')); end
if isempty(threshold), threshold = 0.75; end
if ~(isscalar(threshold) && isfinite(threshold)), error('threshold must be one finite number ([] = default)'); end
if threshold < 0, error('%s: threshold is a Glass''s delta >= 0', mode); end
is_animal = mode == "animal_ttest";
if is_animal && threshold > 0 && threshold <= 0.1             % an old p level?
    warning('animal_ttest: threshold %g is a Glass''s delta cutoff; set the p level with alpha (now %g)', threshold, opt.alpha);
end
if opt.ind_AP < 3 && ~isempty(opt.roi_d), error('Use ind_AP or roi_d, not both (anterior = ROI-1 and ROI-3, posterior = ROI-2 and ROI-4)'); end
padj = opt.p_adjust; if strlength(padj) == 0, padj = AS_lib.ternary(is_animal, "none", "BH"); end
if ~is_animal && padj == "BH_within", padj = "BH"; end        % cell_original's BH is within the cell type already
is_rank = mode == "cell_original" && ismember(AS_name, D.rank_scores);
alpha = opt.alpha;                                            % significance level of the calls
use_q = ismember(padj, ["BH", "BH_within"]) && ~is_rank;
gs = unique(opt.gene_sets, 'stable'); if isempty(gs), gs = D.gene_sets; end
js = AS_lib.parse_contrasts(opt.contrasts, D);
sub = AS_lib.subsample_settings(opt.subsample, opt.subsample_value, opt.subsample_min, opt.subsample_draws, opt.subsample_seed);
if sub.rule ~= "none" && sub.min < opt.min_cells_replicate && is_animal
    warning('subsample_min (%d) < min_cells_replicate (%d): animals cut to fewer than %d cells are left out of the t-tests', ...
            sub.min, opt.min_cells_replicate, opt.min_cells_replicate);
end
if is_rank, fprintf('%s in cell_original: raw rank-sum p < %g, no effect-size cutoff (threshold not used)\n', AS_name, alpha); end
for g = gs                                                    % fail before reading the metadata
    f = fullfile(opt.as_dir, "activity_scores_" + g + ".csv");
    if ~isfile(f), error('Activity score file not found: %s', f); end
    if ~ismember(AS_name, AS_lib.score_columns(opt.as_dir, g))
        error('%s has no column %s%s', f, AS_name, AS_lib.ternary(AS_name == "AS_SCT_PCA_all", ...
              " (score files from activity_score.R before v3 have no AS_SCT_PCA_all)", ""));
    end
end

% Labels, rule and folder name
thr_s = compose("%g", threshold); a_s = compose("%g", alpha);
eff = ["Glass's delta", "glass_delta"]; thr_tag = "glass" + thr_s; short = "Glass's delta > " + thr_s;
switch mode
    case "cell_original"
        rule = AS_lib.ternary(use_q, "q < ", "raw LSD p < ") + a_s + ", " + short;
        stat_desc = AS_lib.ternary(use_q, "BH-FDR within the cell type over all pairwise comparisons (previous rules)", "raw LSD p (no FDR)");
        if is_rank
            short = "rank-sum p < " + a_s; rule = "raw rank-sum p < " + a_s + ", no effect-size cutoff (previous rules)";
            stat_desc = "raw two-sided rank-sum p (previous rules: no FDR)";
        end
    case "animal_ttest"
        rule = AS_lib.ternary(use_q, "q < ", "raw p < ") + a_s + ", " + short;
        stat_desc = "raw one-sided t-test p of the animal means (no FDR)";
        if padj == "BH"
            stat_desc = "BH-FDR per direction over all cell types x the family_pairs contrasts (each other contrast on its own)";
        elseif padj == "BH_within"
            stat_desc = "BH-FDR per direction within the cell type over the contrasts of the run";
        end
end
tags = settings_tags(opt, mode, padj, js, P) + sub.tag;
gs_tag = "";                                                  % gene sets other than the 8 (folder only, not the label)
if ~isequal(sort(gs), sort(D.gene_sets))
    gs_tag = "_gs-" + strjoin([intersect(D.gene_sets, gs, 'stable'), setdiff(gs, D.gene_sets, 'stable')], "+");
end
out_dir = opt.out_dir; if strlength(out_dir) == 0, out_dir = fullfile(P.code_dir, "results", "activity"); end
K = struct('D', D, 'mode', mode, 'is_rank', is_rank, 'cluster', opt.level == "cluster", 'js', js, ...
           'comp', union(js, opt.family_pairs), 'family_pairs', opt.family_pairs, 'padj', padj, 'alpha', alpha, ...
           'cut', threshold, 'min_rep', opt.min_replicates, 'mcr', opt.min_cells_replicate, ...
           'thr', struct('num_cl', opt.thr_num_cl, 'num_st', opt.thr_num_st, 'num_b', opt.thr_num_b));

%% Metadata, then the tests per gene set
M = AS_lib.load_meta(opt);
st_keep = AS_lib.read_supertype_list(opt.st_file);
nP = size(D.pairs, 2); nJ = numel(js); Rs = cell(numel(gs), 1);
for gi = 1:numel(gs)
    g = gs(gi);
    [T, im] = AS_lib.match_scores(AS_lib.read_scores(opt.as_dir, g, AS_name), M, st_keep, g);
    x = T.(AS_name); ci = M.meta.cond_i(im); rep = M.meta.replicate(im);
    if all(isnan(x)), warning('%s / %s: the score was not computed for any cell; every test is NT', g, AS_name); end
    U = AS_lib.units(T, M.meta(im, :), M.tax, opt.level);
    [SUB, target] = AS_lib.subsample_units(U.cells, rep, U.seed_key, sub);
    if sub.rule ~= "none"
        fprintf('  %s level, subsampling %s: %.1f%% of the cells kept per draw\n', opt.level, sub.label, ...
                100 * sum(cellfun(@numel, SUB(:, 1))) / sum(cellfun(@numel, U.cells)));
    end
    Z = cell(1, size(SUB, 2));
    for b = 1:size(SUB, 2), Z{b} = unit_tests(SUB(:, b), x, ci, rep, K); end
    Z = combine_draws(Z);

    % Long table: gene set, then unit, then contrast
    nU = numel(U.key); [jj, uu] = ndgrid(js, 1:nU); jj = jj(:); uu = uu(:); k = sub2ind([nU, nP], uu, jj);
    lab = D.pair_label(jj);
    Rs{gi} = table(repmat(g, numel(k), 1), U.key(uu), U.id(uu), U.label(uu), U.supertype(uu), jj, lab(:), ...
                   Z.n_t(k), Z.n_c(k), Z.nr_t(k), Z.nr_c(k), Z.eff(k), Z.d(k), Z.p(k), Z.q(k), Z.call(k), ...
                   ismember(Z.call(k), ["UP", "DOWN"]), Z.stab(k), target(uu), ...
                   'VariableNames', {'gene_set', 'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast', ...
                   'n_test', 'n_ctrl', 'nrep_test', 'nrep_ctrl', 'effect', 'd_animal', 'p', 'q', 'call', 'significant', ...
                   'stability', 'sub_target'});
    c = Rs{gi}.call;
    fprintf('%s / %s / %s (%s): %d UP, %d DOWN, %d NS, %d NT of %d %s x contrast tests\n', g, AS_name, mode, rule, ...
            sum(c == "UP"), sum(c == "DOWN"), sum(c == "NS"), sum(c == "NT"), numel(c), opt.level);
end
R = vertcat(Rs{:});

%% Settings
folder = fullfile(out_dir, M.tag, AS_name, mode + "_" + opt.level + "_" + thr_tag + tags + gs_tag);
lab = [AS_name, mode, short, opt.level]; if ~isempty(opt.roi_d), lab(end + 1) = M.AP; end
if strlength(tags) > 0, lab(end + 1) = extractAfter(tags, 1); end
S = struct('AS_name', AS_name, 'mode', mode, 'level', opt.level, 'threshold', threshold, ...
           'effect_cutoff', AS_lib.ternary(is_rank, 0, threshold), 'alpha', alpha, 'p_adjust', padj, ...
           'effect_type', eff(1), 'effect_file', eff(2), 'stat', AS_lib.ternary(use_q, "FDR", "p"), 'stat_desc', stat_desc, ...
           'rule', rule, 'label', strjoin(lab, " | "), ...
           'gene_sets', gs, 'contrasts', js, 'contrast_labels', D.pair_label(js), 'family_pairs', opt.family_pairs, ...
           'min_replicates', opt.min_replicates, 'min_cells_replicate', opt.min_cells_replicate, ...
           'thr_num_cl', opt.thr_num_cl, 'thr_num_st', opt.thr_num_st, 'thr_num_b', opt.thr_num_b, 'subsample', sub, ...
           'exclude_ids', M.exclude_ids, 'exclude_col', M.exclude_col, 'ind_AP', opt.ind_AP, 'roi_d', unique(opt.roi_d), 'AP', M.tag, ...
           'rep_col', opt.rep_col, 'type_label', opt.type_label, 'as_dir', opt.as_dir, 'meta_file', opt.meta_file, ...
           'tax_file', opt.tax_file, 'st_file', opt.st_file, 'folder', AS_lib.ternary(opt.save, folder, ""), ...
           'date', string(datetime('now')));
R.Properties.UserData = S;

%% Files
if opt.save
    if ~isfolder(folder), mkdir(folder); end
    writetable(R, fullfile(folder, "all_results.csv"));
    AS_lib.write_json(fullfile(folder, "settings.json"), S);
    sig = R.significant;
    st = AS_lib.ternary(use_q, ["q", "FDR"], ["p", "pvalue"]);
    vs = [st; "effect", eff(2)]; if is_animal, vs = [vs; "d_animal", "animal_d"]; end
    for v = vs'
        write_wide(R, R.(v(1)), nJ, D.pair_label(js), fullfile(folder, v(2) + ".csv"));
        w = R.(v(1)); w(~sig) = NaN;
        write_wide(R, w, nJ, D.pair_label(js), fullfile(folder, v(2) + "_sig.csv"));
    end
    write_wide(R, R.call, nJ, D.pair_label(js), fullfile(folder, "call.csv"));
    C = unique(R(:, ["gene_set", "contrast_i", "contrast"]), 'stable');
    for c = ["UP", "DOWN", "NS", "NT"]
        C.("n_" + c) = arrayfun(@(i) sum(R.gene_set == C.gene_set(i) & R.contrast_i == C.contrast_i(i) & R.call == c), (1:height(C))');
    end
    writetable(C, fullfile(folder, "summary_counts.csv"));
    fprintf('Results in %s\n', folder);
end

%% Plots (saved in plots/ with save, replacing those of an earlier run; else shown)
pd = fullfile(folder, "plots");
if opt.save && isfolder(pd)
    old = dir(pd); old = old(~cellfun(@isempty, regexp({old.name}, '^(.+_(dotplot|heatmap)|overview_counts)\.(png|pdf)$', 'once')));
    for f = old', delete(fullfile(pd, f.name)); end
end
if opt.plot ~= "none"
    types = AS_lib.ternary(opt.plot == "both", ["heatmap", "dotplot"], opt.plot);
    for t = [types, "counts"]
        file = AS_lib.ternary(opt.save, fullfile(pd, AS_lib.ternary(t == "counts", "overview_counts", "*_" + t)), "");
        AS_activity_plot(R, 'type', t, 'units', opt.plot_units, 'contrasts', opt.plot_contrasts, 'max_units', opt.max_units, 'file', file);
    end
end
end

%% ------------------------------------------------------------------------------------------
function Z = unit_tests(cells, x, ci, rep, K)
% Tests of every unit x contrast on the given cells of each unit (one draw)
D = K.D; nU = numel(cells); nP = size(D.pairs, 2);
[Z.n_t, Z.n_c, Z.nr_t, Z.nr_c, Z.eff, Z.d, Z.p, Z.q] = deal(nan(nU, nP)); Z.call = repmat("NT", nU, nP);
if K.mode == "cell_original"
    for u = 1:nU
        O = AS_lib.original_unit(x(cells{u}), ci(cells{u}), K.cluster, K.is_rank, K.js, D, K.thr);
        [up, dn] = AS_lib.original_calls(O, K.is_rank, K.cut, K.alpha, K.padj == "BH");
        Z.n_t(u, :) = O.n_t; Z.n_c(u, :) = O.n_c; Z.eff(u, :) = O.eff; Z.p(u, :) = O.p;
        if K.padj == "BH", Z.q(u, :) = O.q; end
        Z.call(u, O.tested) = "NS"; Z.call(u, up) = "UP"; Z.call(u, dn) = "DOWN";
    end
    return
end
[Pu, Pd, Qu, Qd, MD] = deal(nan(nU, nP)); elig = false(nU, nP); mn = max(2, K.min_rep);
for u = 1:nU                                                  % animal_ttest
    cu = cells{u}; cc = ci(cu);
    for j = K.comp                                            % the whole BH family
        it = cu(cc == D.pairs(2, j)); ic = cu(cc == D.pairs(1, j));
        it = it(~isnan(x(it))); ic = ic(~isnan(x(ic)));
        Z.n_t(u, j) = numel(it); Z.n_c(u, j) = numel(ic);
        [a, kt] = means_of(x(it), rep(it), K.mcr); [b, kc] = means_of(x(ic), rep(ic), K.mcr);
        Z.nr_t(u, j) = numel(a); Z.nr_c(u, j) = numel(b);
        elig(u, j) = min(numel(a), numel(b)) >= mn;
        if elig(u, j)                                         % Glass's delta on the cells of the animals tested
            [Pu(u, j), Pd(u, j), Z.d(u, j), MD(u, j)] = AS_lib.animal_ttest(a, b, mn);
            Z.eff(u, j) = AS_lib.glass_delta(x(ic(kc)), x(it(kt)));
        end
    end
end
if K.padj == "BH"                                             % per direction; family_pairs together, other contrasts alone
    for f = [{K.family_pairs}, num2cell(setdiff(K.js, K.family_pairs))]
        in_f = elig & ismember(1:nP, f{1});
        Qu(in_f) = AS_lib.bh(Pu(in_f)); Qd(in_f) = AS_lib.bh(Pd(in_f));
    end
    sig_u = Qu < K.alpha; sig_d = Qd < K.alpha;
elseif K.padj == "BH_within"                                  % per direction within each unit, over the contrasts js
    for u = 1:nU
        in_u = elig(u, :) & ismember(1:nP, K.js);
        Qu(u, in_u) = AS_lib.bh(Pu(u, in_u)); Qd(u, in_u) = AS_lib.bh(Pd(u, in_u));
    end
    sig_u = Qu < K.alpha; sig_d = Qd < K.alpha;
else
    sig_u = Pu < K.alpha; sig_d = Pd < K.alpha;
end
up = elig & sig_u & MD > 0 & Z.eff > K.cut; dn = elig & sig_d & MD < 0 & Z.eff < -K.cut;   % direction of the
pos = MD >= 0;                                                                              % animal-mean difference
Z.p = Pd; Z.p(pos) = Pu(pos); Z.q = Qd; Z.q(pos) = Qu(pos);
Z.call(elig) = "NS"; Z.call(up) = "UP"; Z.call(dn) = "DOWN";
end

function [m, keep] = means_of(x, rep, mcr)
% Animal means of the animals with >= mcr cells (x without NaN), and which cells belong to them
m = zeros(0, 1); keep = false(numel(x), 1); if isempty(x), return; end
[mu, k] = AS_lib.animal_means(x(:), rep(:), ones(numel(x), 1)); m = mu(k >= mcr);
[~, ~, ia] = unique(rep(:)); keep = k(ia) >= mcr;
end

function Z = combine_draws(Zs)
% Majority call, its share of the draws and the medians of the numbers
Z = Zs{1};
if isscalar(Zs), Z.stab = ones(size(Z.call)); return; end
C = cellfun(@(z) z.call, Zs, 'UniformOutput', false); [Z.call, Z.stab] = AS_lib.majority(cat(3, C{:}));
for f = ["n_t", "n_c", "nr_t", "nr_c", "eff", "d", "p", "q"]
    Z.(f) = AS_lib.median_draws(cellfun(@(z) z.(f), Zs, 'UniformOutput', false));
end
end

function t = settings_tags(opt, mode, padj, js, P)
% Folder-name tags of the settings that differ from fixed reference values (not the option defaults, so
% that folder names stay the same as in AS_v1: min_replicates 2, min_cells_replicate 3, thr_num_* 10)
t = "";
if opt.alpha ~= 0.05, t = t + "_alpha" + compose("%g", opt.alpha); end
if mode == "cell_original" && padj == "none", t = t + "_rawp"; end
if mode == "animal_ttest" && padj == "BH", t = t + "_BH"; end
if mode == "animal_ttest" && padj == "BH_within", t = t + "_BHwithin"; end
D = AS_lib.design();
if ~isequal(js, 1:size(D.pairs, 2)), t = t + "_c" + strjoin(string(js), "-"); end
if ~isequal(opt.family_pairs, D.family_pairs), t = t + "_fam" + strjoin(string(opt.family_pairs), "-"); end
f = ["min_replicates", "min_cells_replicate", "thr_num_cl", "thr_num_st", "thr_num_b"];
short = ["minrep", "mincellrep", "numcl", "numst", "numb"]; def = [2 3 10 10 10];
for i = 1:numel(f)
    if opt.(f(i)) ~= def(i), t = t + "_" + short(i) + compose("%g", opt.(f(i))); end
end
if opt.rep_col ~= "Exp_condition_d", t = t + "_rep-" + opt.rep_col; end
if opt.type_label ~= "rf", t = t + "_" + opt.type_label; end
[~, nm] = fileparts(opt.st_file); [~, nm0] = fileparts(P.st_file);
if strlength(opt.st_file) == 0, t = t + "_allst"; elseif nm ~= nm0, t = t + "_st-" + nm; end
nm = folder_name(opt.as_dir); if nm ~= folder_name(P.as_dir), t = t + "_as-" + nm; end
end

function n = folder_name(d)
[~, n, e] = fileparts(regexprep(d, '[\\/]+$', '')); n = n + e;
end

function write_wide(R, v, nJ, labels, f)
% Units x contrasts (R ordered by gene set, unit, contrast)
W = R(1:nJ:end, ["gene_set", "unit", "cluster_id", "unit_label", "supertype"]);
writetable([W, array2table(reshape(v, nJ, [])', 'VariableNames', cellstr(labels))], f);
end
