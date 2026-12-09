classdef AS_lib
% Shared code of AS_benchmark, AS_activity, AS_activity_plot and AS_activity_compare (see README.md).

methods (Static)

function P = paths()
% Default input files and folders
a = 'path/to/2023_HY-EA';   % NOTE: set to your project folder (it holds submission_2/ and submission_4/)
P.analysis  = string(fullfile(a, 'submission_4/Analysis'));
P.as_dir    = fullfile(P.analysis, "Activity_score/supertype_rf_new_v1");
P.code_dir  = string(fileparts(mfilename('fullpath')));        % this folder; default outputs in <code_dir>/results
P.meta_file = fullfile(P.analysis, "csv/meta_Neuron_scVI.HY_EA_all.csv");
P.st_file   = fullfile(P.analysis, "csv/cell_type_info/st.df.act_rf.csv");
P.tax_file  = string(fullfile(a, 'submission_2/Materials/WMB_Taxonomy_AIT21.xlsx'));
% P.ref_file  = string(fullfile(a, 'submission_2/Figures/scratch/Fig_S13/Beh_ref_info_mat_v4.xlsx'));
P.ref_file  = string(fullfile(a, 'submission_4/Figures/scratch/Fig_S13/Beh_ref_info_mat_v5.xlsx'));
end

function D = design()
% Conditions, the nine behavior contrasts, gene sets, scores and modes
D.Behavior      = ["Control_M", "Attack_M", "Sexual_M", "Control_F", "Sexual_F", "Control_Fear", "Fear_strong", ...
                   "Control_Feeding", "Fasting", "Re-fed_0.5", "Control_Mother", "Maternal_Aggression"];
D.Behavior_disp = ["Control-M", "Attack-M", "Sexual-M", "Control-F", "Sexual-F", "Control-Fear", "Predator Fear", ...
                   "Control-Feeding", "Fasting", "Fasting + Re-fed", "Control-Mom", "Attack-Mom"];
D.Paradigm      = ["male", "male", "male", "female", "female", "fear", "fear", "feeding", "feeding", "feeding", ...
                   "maternal", "maternal"];
D.pairs         = [1 1 2 4 6 8 8 9 11; 2 3 3 5 7 9 10 10 12];      % row 1 = control, row 2 = test
D.pair_label    = D.Behavior_disp(D.pairs(2, :)) + " vs. " + D.Behavior_disp(D.pairs(1, :));
D.family_pairs  = [1 2 4 5 6 7 8 9];                                % test vs control (3 = Sexual-M vs. Attack-M)
D.gene_sets     = ["rPRG_T", "rPRG_H", "IEG_Kim", "rPRG_T_dPRG_T", "rPRG_T_rPRG_H", "rPRG_T_rPRG_H_dPRG_T", ...
                   "rPRG_T_rPRG_H_IEG_Kim", "rPRG_T_rPRG_H_dPRG_T_IEG_Kim"];
D.scores        = ["AS_PCA_all", "AS_SCT_PCA_all", "AS_PCA_F", "AS_SCT_PCA_F", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"];
D.score_labels  = ["PCA (all)", "PCA (all_SCT)", "PCA (filtered)", "PCA (filtered_SCT)", "sPLS-DA (SCT)", "AUCell", "UCell"];
D.supervised    = [false false false false true false false];       % sPLS-DA uses the condition labels
D.rank_scores   = ["AS_AUCell", "AS_UCell"];
D.score_aliases = ["AS_noSCT_PCA", "AS_PCA_F"; "AS_SCT_PCA", "AS_SCT_PCA_F"];   % names before activity_score.R v3 (old, new)
D.modes         = ["cell_original", "animal_ttest"];
end

function j = parse_contrasts(c, D)
% Contrast indices from indices, a logical mask or labels ("Attack-M vs. Control-M", "vs" also accepted)
nP = size(D.pairs, 2);
if islogical(c), c = find(c); end
if ischar(c) || iscellstr(c), c = string(c); end
if isstring(c)
    [tf, c] = ismember(replace(c, " vs. ", " vs "), replace(D.pair_label, " vs. ", " vs "));
    if any(~tf), error('Unknown contrasts. Use indices 1-%d or labels: %s', nP, strjoin(D.pair_label, '; ')); end
end
j = unique(c(:)', 'stable');
if isempty(j) || any(~ismember(j, 1:nP)), error('contrasts must be indices 1-%d', nP); end
end

function M = load_meta(o)
% Metadata of the cells (columns sample_id, cond, cond_i, replicate, roi_d, supertype, cluster) after
% leaving out animals and selecting the A/P half or the ROIs. o: meta_file, tax_file, rep_col, type_label,
% exclude_ids, exclude_col ("" = rep_col), ind_AP (1 anterior, 2 posterior, 3 all), roi_d (optional: k of
% "ROI-k" to keep, [] = all), min_replicates.
D = AS_lib.design();
tax = readtable(o.tax_file, 'VariableNamingRule', 'preserve', 'TextType', 'string');
tax = tax(:, {'cluster_id', 'cluster_id_label', 'supertype_id_label'});
exclude_col = string(o.exclude_col); if strlength(exclude_col) == 0, exclude_col = string(o.rep_col); end
exclude_ids = unique(string(o.exclude_ids(:))); exclude_ids = exclude_ids(strlength(exclude_ids) > 0);
fprintf('Reading %s\n', o.meta_file);
mo    = detectImportOptions(o.meta_file, 'VariableNamingRule', 'preserve', 'TextType', 'string');
mcols = ["sample_id", "Exp_condition_F", o.rep_col, "roi_d", o.type_label + "_AIT21_supertype_id_label", o.type_label + "_AIT21_cluster_id"];
cl_from_label = ~ismember(mcols(6), string(mo.VariableNames)) && ismember(mcols(6) + "_label", string(mo.VariableNames));
if cl_from_label, mcols(6) = mcols(6) + "_label"; end       % older metadata: cluster ids from the labels
own_col = ~isempty(exclude_ids) && ~ismember(exclude_col, mcols);
if own_col, mcols(7) = exclude_col; end
miss = setdiff(mcols, string(mo.VariableNames));
if ~isempty(miss), error('Not in %s: %s', o.meta_file, strjoin(miss, ', ')); end
mo.SelectedVariableNames = cellstr(mcols);
mo   = setvartype(mo, cellstr(mcols([1:5, 7:numel(mcols)])), 'string');
mo   = setvartype(mo, cellstr(mcols(6)), AS_lib.ternary(cl_from_label, 'string', 'double'));
meta = readtable(o.meta_file, mo);
meta.Properties.VariableNames(1:6) = {'sample_id', 'cond', 'replicate', 'roi_d', 'supertype', 'cluster'};
if own_col, meta.Properties.VariableNames{7} = 'exclude_key'; end
if cl_from_label
    [tf, loc] = ismember(meta.cluster, tax.cluster_id_label);
    if any(~tf), error('%d cells have a cluster label that is not in the taxonomy (e.g. "%s")', sum(~tf), meta.cluster(find(~tf, 1))); end
    meta.cluster = tax.cluster_id(loc);
end
[~, meta.cond_i] = ismember(meta.cond, D.Behavior);
if any(meta.cond_i == 0), error('Conditions not in Behavior: %s', strjoin(unique(meta.cond(meta.cond_i == 0)), ', ')); end
[~, ~, icl] = unique(meta.cluster);
n_st = accumarray(icl, double(findgroups(meta.supertype)), [], @(v) numel(unique(v)));
if any(n_st > 1), warning('%d clusters have cells in more than one supertype in the metadata', sum(n_st > 1)); end
M = struct('tax', tax, 'drop_cells', strings(0, 1), 'excluded_animals', table(), 'exclude_ids', exclude_ids, 'exclude_col', exclude_col);
if ~isempty(exclude_ids)
    if own_col, key = meta.exclude_key; else, key = string(meta{:, find(mcols(1:6) == exclude_col, 1)}); end
    unknown = setdiff(exclude_ids, key);
    if ~isempty(unknown), error('exclude_ids not found in %s: %s (values there: %s)', exclude_col, strjoin(unknown, ', '), strjoin(unique(key)', ', ')); end
    drop = ismember(key, exclude_ids);
    [gk, id, cnd] = findgroups(key(drop), meta.cond(drop));
    M.excluded_animals = table(id, cnd, splitapply(@numel, find(drop), gk), 'VariableNames', {char(exclude_col), 'condition', 'n_cells'});
    fprintf('  leaving out %d animals (%s), %d cells\n', numel(exclude_ids), exclude_col, sum(drop));
    M.drop_cells = meta.sample_id(drop); meta = meta(~drop, :);
    [gc, cnd] = findgroups(meta.cond);
    n_rep = splitapply(@(r) numel(unique(r)), meta.replicate, gc); low = n_rep < max(2, o.min_replicates);
    if any(low), warning('Fewer than %d replicates left in: %s', max(2, o.min_replicates), strjoin(cnd(low) + " (" + n_rep(low) + ")", ', ')); end
end
meta.roi_AP = 2 - mod(double(extractAfter(meta.roi_d, "ROI-")), 2);   % ROI-1/3 -> 1 (anterior), ROI-2/4 -> 2
if o.ind_AP < 3, M.drop_cells = [M.drop_cells; meta.sample_id(meta.roi_AP ~= o.ind_AP)]; meta = meta(meta.roi_AP == o.ind_AP, :); end
AP = ["Anterior", "Posterior", "All"]; lab = AP(o.ind_AP);
roi = []; if isfield(o, 'roi_d'), roi = unique(o.roi_d(:))'; end
if ~isempty(roi)                                              % the cells of the listed ROIs only
    roi_k = double(extractAfter(meta.roi_d, "ROI-")); have = unique(roi_k(~isnan(roi_k)))';
    if ~all(ismember(roi, have))
        error('roi_d %s: no cells in %s%s (ROIs there: %s)', strjoin(string(setdiff(roi, have)), ', '), o.meta_file, ...
              AS_lib.ternary(isempty(exclude_ids), "", " after exclude_ids"), strjoin("ROI-" + have, ', '));
    end
    c0 = unique(meta.cond);                                   % every condition, also one with no animal in these ROIs
    keep = ismember(roi_k, roi); M.drop_cells = [M.drop_cells; meta.sample_id(~keep)]; meta = meta(keep, :);
    lab = "ROI-" + strjoin(string(roi), "+");
    n_rep = arrayfun(@(c) numel(unique(meta.replicate(meta.cond == c))), c0); low = n_rep < max(2, o.min_replicates);
    if any(low), warning('%s: fewer than %d replicates in: %s', lab, max(2, o.min_replicates), strjoin(c0(low) + " (" + n_rep(low) + ")", ', ')); end
end
if height(meta) == 0, error('No cells left after exclude_ids / ind_AP / roi_d'); end
fprintf('  %d cells (%s), %d replicates\n', height(meta), lab, numel(unique(meta.replicate)));
M.meta = meta; M.AP = lab;
M.tag = M.AP; if ~isempty(exclude_ids), M.tag = M.tag + "_excl_" + strjoin(regexprep(exclude_ids, '[^A-Za-z0-9.-]+', '-'), "+"); end
end

function st = read_supertype_list(f)
% Supertypes to analyze (column supertype_id_label); "" = all
st = strings(0, 1);
if strlength(f) == 0, return; end
so = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
if ~ismember("supertype_id_label", string(so.VariableNames)), error('%s has no supertype_id_label column', f); end
so = setvartype(so, 'supertype_id_label', 'string');
st = unique(readtable(f, so).supertype_id_label);
end

function T = read_scores(as_dir, gene_set, AS_name)
% activity_scores_<gene_set>.csv from activity_score.R: cell, cell_type, condition, AS_* (NA = not computed).
% Files from activity_score.R before v3 are read with the v3 score names (see score_aliases).
f = fullfile(as_dir, "activity_scores_" + gene_set + ".csv");
if ~isfile(f), error('Activity score file not found: %s', f); end
o = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
o.VariableNames = cellstr(AS_lib.renamed_scores(string(o.VariableNames)));
miss = setdiff(["cell", "cell_type", "condition", AS_name], string(o.VariableNames));
if ~isempty(miss)
    error('%s lacks columns: %s%s', f, strjoin(miss, ', '), AS_lib.ternary(ismember("AS_SCT_PCA_all", miss), ...
          " (score files from activity_score.R before v3 have no AS_SCT_PCA_all)", ""));
end
o.SelectedVariableNames = cellstr(["cell", "cell_type", "condition", AS_name]);
o = setvartype(o, {'cell', 'cell_type', 'condition'}, 'string');
o = setvartype(o, cellstr(AS_name), 'double');
o = setvaropts(o, cellstr(AS_name), 'TreatAsMissing', {'NA', ''});
T = readtable(f, o);
end

function v = renamed_scores(v)
% Column names with the score names of activity_score.R before v3 replaced by the v3 names
A = AS_lib.design().score_aliases;
for i = 1:size(A, 1)
    k = v == A(i, 1);
    if any(k) && ~any(v == A(i, 2)), v(k) = A(i, 2); end
end
end

function s = score_columns(as_dir, gene_set)
% Scores (in D.scores order, v3 names) found in activity_scores_<gene_set>.csv
f = fullfile(as_dir, "activity_scores_" + gene_set + ".csv");
if ~isfile(f), error('Activity score file not found: %s', f); end
v = AS_lib.renamed_scores(string(detectImportOptions(f, 'VariableNamingRule', 'preserve').VariableNames));
D = AS_lib.design(); s = D.scores(ismember(D.scores, v));
end

function [T, im, info] = match_scores(T, M, st_keep, gene_set)
% Scored cells of the listed supertypes whose supertype matches the metadata; im = their metadata rows
if ~isempty(st_keep), T = T(ismember(T.cell_type, st_keep), :); end
info.n_file = height(T);
drop = ismember(T.cell, M.drop_cells); info.n_dropped = sum(drop); T = T(~drop, :);
[tf, im] = ismember(T.cell, M.meta.sample_id);
ok = tf; ok(tf) = T.cell_type(tf) == M.meta.supertype(im(tf));
info.n_missing = sum(~tf); info.n_mismatch = sum(tf) - sum(ok);
if info.n_missing > 0, warning('%s: %d scored cells are not in the metadata; dropped', gene_set, info.n_missing); end
if info.n_mismatch > 0, warning('%s: %d cells have a different supertype in the score file than in the metadata; dropped', gene_set, info.n_mismatch); end
n_cond = sum(T.condition(ok) ~= M.meta.cond(im(ok)));
if n_cond > 0, warning('%s: %d cells have a different condition than in the metadata', gene_set, n_cond); end
T = T(ok, :); im = im(ok); info.n_used = height(T);
if height(T) == 0, error('%s: no scored cells match the metadata', gene_set); end
end

function U = units(T, meta, tax, level)
% Cells (indices into T) of every cluster (from the metadata rows meta of T's cells) or supertype (score file)
if level == "cluster"
    [id, ~, grp] = unique(meta.cluster);
    [tf, loc] = ismember(id, tax.cluster_id);
    key = string(id); label = key; st = strings(size(id));
    label(tf) = tax.cluster_id_label(loc(tf)); st(tf) = tax.supertype_id_label(loc(tf));
    seed = "cl:" + key;
else
    [key, ~, grp] = unique(T.cell_type); id = nan(size(key)); label = key; st = key; seed = "st:" + key;
end
U = struct('level', string(level), 'key', key, 'id', id, 'label', label, 'supertype', st, 'seed_key', seed, ...
           'cells', {accumarray(grp, (1:height(T))', [], @(v) {sort(v)})});
end

function n = replicate_counts(a, min_cells_replicate)
% replicates with >= min_cells_replicate cells
if isempty(a), n = 0; return; end
[~, ~, ia] = unique(a); n = sum(accumarray(ia, 1) >= min_cells_replicate);
end

function [mu, k, rc] = animal_means(x, rep, ci)
% Per replicate of the given cells: mean of the non-NaN scores, their number, and the condition
[~, ~, ia] = unique(rep); nr = max([ia; 0]);
rc = zeros(nr, 1); rc(ia) = ci;
ok = ~isnan(x);
k = accumarray(ia(ok), 1, [nr 1]); mu = accumarray(ia(ok), x(ok), [nr 1]) ./ k;
end

function [p_up, p_dn, d, md, n1, n2] = animal_ttest(a, b, min_n)
% One-sided pooled two-sample t-tests of the animal means a (test) vs b (control), as ttest2;
% d = mean difference in pooled-SD units (NaN when the SD is 0); NaN with < min_n means per group
n1 = numel(a); n2 = numel(b); [p_up, p_dn, d, md] = deal(NaN);
if n1 < min_n || n2 < min_n, return; end
df = n1 + n2 - 2; s2 = ((n1 - 1) * var(a) + (n2 - 1) * var(b)) / df; md = mean(a) - mean(b);
t = md / sqrt(s2 * (1 / n1 + 1 / n2));
p_up = tcdf(t, df, 'upper'); p_dn = tcdf(t, df);
if s2 > 0, d = md / sqrt(s2); end
end

function q = bh(p)
% Benjamini-Hochberg adjusted p-values (NaN entries ignored)
q = nan(size(p)); ok = ~isnan(p); pp = p(ok); m = numel(pp);
if m == 0, return; end
[ps, o] = sort(pp(:)); qs = ps .* m ./ (1:m)';
qs = min(1, flipud(cummin(flipud(qs))));
qq = zeros(m, 1); qq(o) = qs; q(ok) = qq;
end

function e = glass_delta(xc, xt)
% Glass's delta of test vs control in control-SD units (+/-Inf when the control SD is 0)
r = meanEffectSize(xc, xt, Effect = "glass", ConfidenceIntervalType = "none");
e = -r.Effect;
end

function O = original_unit(x, ci, is_cluster, is_rank, js, D, thr)
% Previous rules in one cell type, for the contrasts js: anova1 + LSD + BH over all pairs of the cell
% type (PCA/sPLS scores) or a raw two-sided rank-sum test (AUCell/UCell). Returns per contrast the
% cell numbers, Glass's delta, p (LSD or rank-sum), q (BH; NaN for rank scores), whether a call can be
% made (tested) and the mean difference. thr: num_cl, num_st, num_b.
nP = size(D.pairs, 2);
[O.n_t, O.n_c, O.eff, O.p, O.q, O.mdiff] = deal(nan(1, nP)); O.tested = false(1, nP);
ok = ~isnan(x); x = x(ok); ci = ci(ok); ci = ci(:);          % column also for a one-cell unit (scalar input)
nb = accumarray(ci, 1, [numel(D.Behavior), 1]);
O.n_t(js) = nb(D.pairs(2, js)); O.n_c(js) = nb(D.pairs(1, js));
if isempty(x), return; end
if is_cluster, gate = numel(x) > thr.num_cl && sum(nb > 0) > 1 && max(nb) >= thr.num_cl;
else, gate = numel(x) > thr.num_st && sum(nb > 0) > 1; end
if ~is_rank
    if ~gate, return; end
    [~, ~, stats] = anova1(x, cellstr(D.Behavior_disp(ci)), 'off');
    [MC, ~, ~, gname] = multcompare(stats, 'CriticalValueType', 'lsd', 'Display', 'off');
    q_all = AS_lib.bh(MC(:, 6));
    for j = js
        i1 = find(strcmp(gname, D.Behavior_disp(D.pairs(1, j)))); i2 = find(strcmp(gname, D.Behavior_disp(D.pairs(2, j))));
        if isempty(i1) || isempty(i2), continue; end
        xc = x(ci == D.pairs(1, j)); xt = x(ci == D.pairs(2, j));
        if numel(xc) <= thr.num_b || numel(xt) <= thr.num_b, continue; end
        row = find((MC(:, 1) == i1 & MC(:, 2) == i2) | (MC(:, 1) == i2 & MC(:, 2) == i1));
        O.eff(j) = AS_lib.glass_delta(xc, xt); O.p(j) = MC(row, 6); O.q(j) = q_all(row);
        O.tested(j) = true; O.mdiff(j) = mean(xt) - mean(xc);
    end
else
    if is_cluster && ~gate, return; end
    for j = js
        xc = x(ci == D.pairs(1, j)); xt = x(ci == D.pairs(2, j));
        if isempty(xc) || isempty(xt), continue; end
        O.eff(j) = AS_lib.glass_delta(xc, xt); O.tested(j) = true; O.mdiff(j) = mean(xt) - mean(xc);
        if mean(xc) > 0 || mean(xt) > 0, O.p(j) = ranksum(xc, xt); end   % all zero: no test (n.s.)
    end
end
end

function [up, dn] = original_calls(O, is_rank, cut, alpha, use_q)
% Calls of original_unit results: PCA/sPLS scores q (or p) < alpha and Glass's delta beyond +/-cut
% (strict); rank scores raw p < alpha, direction from the means (no effect-size cutoff)
if is_rank
    sig = O.tested & O.p < alpha; up = sig & O.mdiff > 0; dn = sig & ~(O.mdiff > 0);
else
    v = O.p; if use_q, v = O.q; end
    sig = O.tested & v < alpha; up = sig & O.eff > cut; dn = sig & O.eff < -cut;
end
end

function S = subsample_settings(rule, value, min_cells, draws, seed)
% Checked per-replicate subsampling settings, a label and a file-name tag
if ~(isStringScalar(rule) && ismember(rule, ["none", "fraction", "median", "quantile"]))
    error('subsample must be "none", "fraction", "median" or "quantile"');
end
if ~(isscalar(value) && isnumeric(value)), error('subsample_value must be one number (NaN = the default)'); end
for v = {min_cells, 'subsample_min', 1; draws, 'subsample_draws', 1; seed, 'subsample_seed', 0}'
    if ~(isscalar(v{1}) && isnumeric(v{1}) && v{1} >= v{3} && mod(v{1}, 1) == 0), error('%s must be an integer >= %d', v{2}, v{3}); end
end
S = struct('rule', rule, 'value', value, 'min', min_cells, 'draws', 1, 'seed', seed, 'label', "none", 'tag', "");
if rule == "none", return; end
def = struct('fraction', 0.02, 'median', 1, 'quantile', 0.5);
if isnan(value), value = def.(rule); S.value = value; end
switch rule
    case "fraction", ok = value > 0 && value <= 1;
    case "median",   ok = value > 0 && isfinite(value);
    case "quantile", ok = value >= 0 && value <= 1;
end
if ~ok, error('subsample_value %g is not valid for "%s" (fraction: (0, 1]; median: > 0; quantile: [0, 1])', value, rule); end
S.draws = draws;
what = struct('fraction', "of the cell type's cells", 'median', "x the median cells per replicate", ...
              'quantile', "quantile of the cells per replicate");
S.label = string(sprintf('%s %g (%s; target at least %d cells), %d draws, seed %d', rule, value, what.(rule), min_cells, draws, seed));
S.tag = "_sub" + struct('fraction', "frac", 'median', "med", 'quantile', "q").(rule) + compose('%g', value);
if min_cells ~= 5, S.tag = S.tag + "-min" + min_cells; end
if draws ~= 10, S.tag = S.tag + "-d" + draws; end
if seed ~= 1, S.tag = S.tag + "-seed" + seed; end
end

function [SUB, target] = subsample_units(cells, replicate, keys, S)
% Cells kept per unit and draw: every replicate keeps at most target(u) of its cells in the unit
% (a random subset; one random stream per unit, seeded from the seed and the unit key)
nU = numel(cells); target = nan(nU, 1);
if S.rule == "none", SUB = cells(:); return; end
SUB = cell(nU, S.draws);
for u = 1:nU
    cu = cells{u};
    if isempty(cu), SUB(u, :) = {cu}; continue; end
    [~, ~, ia] = unique(replicate(cu)); k = accumarray(ia, 1);
    switch S.rule
        case "fraction", t = ceil(S.value * numel(cu));
        case "median",   t = ceil(S.value * median(k));
        case "quantile", t = ceil(quantile(k, S.value));
    end
    t = max(t, S.min); target(u) = t;
    big = find(k > t)';
    if isempty(big), SUB(u, :) = {cu}; continue; end
    rs = RandStream('twister', 'Seed', AS_lib.unit_seed(S.seed, keys(u)));
    for b = 1:S.draws
        keep = true(numel(cu), 1);
        for r = big
            idx = find(ia == r);
            keep(idx(randperm(rs, numel(idx), numel(idx) - t))) = false;
        end
        SUB{u, b} = cu(keep);
    end
end
end

function s = unit_seed(seed, key)
% seed of a unit's random stream: polynomial hash of the unit key (e.g. "cl:1031") mixed with the seed
h = 0; for c = double(char(key)), h = mod(h * 131 + c, 4294967291); end
s = mod(h + seed * 2654435761, 2^32);
end

function [CALL, STAB] = majority(C)
% Call made in more than half of the draws (NT when most draws are not testable, else NS) and the
% share of the draws that made it; C = units x contrasts x draws
B = size(C, 3);
CALL = repmat("NS", size(C, 1), size(C, 2));
CALL(sum(C == "NT", 3) > B / 2) = "NT"; CALL(sum(C == "UP", 3) > B / 2) = "UP"; CALL(sum(C == "DOWN", 3) > B / 2) = "DOWN";
STAB = mean(C == CALL, 3);
end

function X = median_draws(Xs)
% Median over draws of equally sized arrays (cell array, one per draw), NaN ignored
d = max(ndims(Xs{1}), 2) + 1; X = median(cat(d, Xs{:}), d, 'omitnan');
end

function write_json(f, st)
fid = fopen(f, 'w'); fprintf(fid, '%s', jsonencode(st, 'PrettyPrint', true)); fclose(fid);
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

end
end
