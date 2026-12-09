%% AS_benchmark: 8 IEG gene sets x 7 activity scores vs. the behavior reference table
% (score files from activity_score.R before v3 have 6 scores; then those 6 are benchmarked)
% Tests every gene set x score in the clusters/supertypes of the reference table (ref_file) and scores the
% calls (TP/FN/FP/TN) for each mode over its threshold grid:
%   cell_original  previous rules (anova1 + LSD + BH; rank-sum for AUCell/UCell), Glass's delta > threshold
%   animal_ttest   one-sided t-test on the animal means; raw p < animal_alpha and Glass's delta > threshold
%                  (animal_p_adjust "BH_within": BH q per direction within each unit over animal_bh_contrasts)
% Usage: AS_benchmark (settings below), or with overrides: AS_opt = struct('subsample', "fraction"); AS_benchmark
% Outputs in <out_dir>/<Anterior|Posterior|All>[_excl_<IDs>][_sub...][_BHwithin[_c...]]: metrics.csv, metrics_by_paradigm.csv,
%   calls_<mode>.csv, reference_tests_animal_ttest.csv, excluded_rows.csv, coverage.csv, excluded_animals.csv,
%   subsample_targets.csv, AS_benchmark_results.mat and the figures of AS_benchmark_figures (all thresholds).
%   See README.md.

%% Settings
P = AS_lib.paths(); D = AS_lib.design();
as_dir    = P.as_dir;                  % activity_scores_<gene set>.csv from activity_score.R
meta_file = P.meta_file; tax_file = P.tax_file; ref_file = P.ref_file;
st_file   = P.st_file;                 % supertypes to benchmark ("" = all scored supertypes)
out_dir   = "";                        % "" = <code folder>/results/benchmark/<as_dir folder name>
IEG_name  = D.gene_sets; AS_name = D.scores; AS_disp = D.score_labels; AS_supervised = D.supervised;
rep_col   = "Exp_condition_d"; type_label = "rf";
exclude_ids = strings(0, 1);           % animals to leave out (values of exclude_col)
exclude_col = "external_donor_name";
ind_AP    = 3;                         % 1 = anterior, 2 = posterior, 3 = all
min_replicates = 2;                    % animal_ttest: max(2, min_replicates) animals per group
min_cells_replicate = 5;               % animal_ttest: cells for an animal to count
n_boot    = 2000;                      % bootstrap resamples (seeded per mode x threshold)
fp_counts_down = false;                % true: a DOWN call on an effect = 0 row is also an FP
thr_num_cl = 10; thr_num_st = 20; thr_num_b = 15; thr_p_val = 0.05;            % cell_original gates and FDR
modes        = ["cell_original", "animal_ttest"];
primary_mode = "cell_original";
glass_grid = [0 0.25 0.5 0.75 1]; glass_primary = 0.75; glass_supertype = 0.5; % Glass's delta
animal_grid = [0 0.25 0.5 0.75 1]; animal_primary = 0.75; animal_alpha = 0.05; % Glass's delta; raw t-test p
animal_p_adjust = "none";              % "none" | "BH_within" (BH per direction within each unit, over animal_bh_contrasts)
animal_bh_contrasts = [1 2 4 5 6 8 9]; % BH_within family (the 7 contrasts of the reference table)
subsample = "none"; subsample_value = NaN; subsample_min = 5; subsample_draws = 10; subsample_seed = 1;

if exist('AS_opt', 'var') && isstruct(AS_opt)
    for f = string(fieldnames(AS_opt))'
        if ~exist(f, 'var'), error('AS_opt.%s is not a setting of AS_benchmark', f); end
        if ismember(f, ["P", "D", "AS_name", "AS_disp", "AS_supervised"]), error('AS_opt.%s cannot be overridden', f); end
        eval(f + " = AS_opt.(f);"); fprintf('Setting from AS_opt: %s\n', f);
    end
    clear AS_opt f
end
modes = unique(reshape(string(modes), 1, []), 'stable'); IEG_name = reshape(string(IEG_name), 1, []);
if ~ismember(ind_AP, 1:3), error('ind_AP must be 1, 2 or 3'); end
bad = setdiff([modes, string(primary_mode)], D.modes);
if ~isempty(bad), error('Unknown modes: %s (use %s)', strjoin(bad, ', '), strjoin(D.modes, ', ')); end
grids = struct('cell_original', glass_grid, 'animal_ttest', animal_grid);
prims = struct('cell_original', glass_primary, 'animal_ttest', animal_primary);
animal_p_adjust = string(animal_p_adjust);
if ~ismember(animal_p_adjust, ["none", "BH_within"]), error('animal_p_adjust must be "none" or "BH_within"'); end
if ~all(ismember(animal_bh_contrasts, 1:size(D.pairs, 2))), error('animal_bh_contrasts must be among 1-%d', size(D.pairs, 2)); end
if animal_p_adjust == "BH_within" && isempty(animal_bh_contrasts), error('animal_p_adjust "BH_within" needs animal_bh_contrasts'); end
bh_fam = AS_lib.ternary(animal_p_adjust == "BH_within", unique(reshape(animal_bh_contrasts, 1, [])), zeros(1, 0));
bh_tag = "";                                                  % folder tag; names the family unless it is the default
if ~isempty(bh_fam) && ismember("animal_ttest", modes)
    bh_tag = "_BHwithin" + AS_lib.ternary(isequal(bh_fam, [1 2 4 5 6 8 9]), "", "_c" + strjoin(string(bh_fam), "-"));
end
rules = struct('cell_original', "Glass's delta > " + compose("%g", glass_grid) + " (previous rules)", ...
               'animal_ttest', AS_lib.ternary(isempty(bh_fam), "raw p < ", "BH-within q < ") + animal_alpha + ...
               ", Glass's delta > " + compose("%g", animal_grid));
for m = modes
    if ~ismember(prims.(m), grids.(m)), error('%s: the primary threshold %g is not in its grid', m, prims.(m)); end
end
if ~isscalar(glass_supertype) || ~all([glass_grid(:); animal_grid(:); glass_supertype] >= 0)
    error('glass_grid, animal_grid, glass_supertype: Glass''s delta thresholds must be >= 0 (glass_supertype one number)');
end
if ~(isscalar(animal_alpha) && animal_alpha > 0 && animal_alpha <= 1), error('animal_alpha must be in (0, 1]'); end
if ~ismember(primary_mode, modes), primary_mode = modes(1); end
sub = AS_lib.subsample_settings(string(subsample), subsample_value, subsample_min, subsample_draws, subsample_seed);
if strlength(out_dir) == 0             % last folder name of as_dir (dots kept)
    out_dir = fullfile(P.code_dir, "results", "benchmark", regexp(string(as_dir), '[^/\\]+(?=[/\\]*$)', 'match', 'once'));
end
have = AS_lib.score_columns(as_dir, IEG_name(1));            % the scores in the files (6 before activity_score.R v3)
if isempty(have), error('No activity score columns (%s) in %s', strjoin(D.scores, ', '), as_dir); end
if ~all(ismember(AS_name, have))
    fprintf('Scores not in the score files of %s (left out): %s\n', as_dir, strjoin(AS_name(~ismember(AS_name, have)), ', '));
    keep = ismember(AS_name, have); AS_name = AS_name(keep); AS_disp = AS_disp(keep); AS_supervised = AS_supervised(keep);
end
nG = numel(IEG_name); nS = numel(AS_name); nP = size(D.pairs, 2); pair_label = D.pair_label;
is_rank = ismember(AS_name, D.rank_scores);
min_n   = max(2, min_replicates);      % animals per group for the t-test
thr_o   = struct('num_cl', thr_num_cl, 'num_st', thr_num_st, 'num_b', thr_num_b);

%% Metadata, reference table, supertype list
M = AS_lib.load_meta(struct('meta_file', meta_file, 'tax_file', tax_file, 'rep_col', rep_col, 'type_label', type_label, ...
    'exclude_ids', {string(exclude_ids)}, 'exclude_col', exclude_col, 'ind_AP', ind_AP, 'min_replicates', min_replicates));
n_an = 0; if ~isempty(M.exclude_ids), disp(M.excluded_animals); n_an = sum(M.excluded_animals.n_cells); end
animal_cells = M.drop_cells(1:n_an);   % load_meta lists the animals' cells first, then the other A/P half
out_dir = fullfile(out_dir, M.tag + sub.tag + bh_tag);
if sub.rule ~= "none", fprintf('Subsampling: %s\n', sub.label); end
if sub.rule ~= "none" && sub.min < min_cells_replicate && ismember("animal_ttest", modes)
    warning('subsample_min (%d) < min_cells_replicate (%d): animals cut below it are left out of animal_ttest', sub.min, min_cells_replicate);
end

ref = read_reference(ref_file, M.tax, D);
nR = height(ref);

st_keep = AS_lib.read_supertype_list(st_file);
if ~isempty(st_keep)
    fprintf('Supertype list: %d supertypes (%s)\n', numel(st_keep), st_file);
    bad = setdiff(unique(ref.supertype), st_keep);
    if ~isempty(bad), warning('Reference supertypes not in the supertype list (their rows cannot be tested): %s', strjoin(bad, ', ')); end
end

%% Statistics per gene set (per subsampling draw; calls by majority over the draws)
G = cell(1, nG); coverage = table(); sub_tab = table();
for g = 1:nG
    t0 = tic;
    T = AS_lib.read_scores(as_dir, IEG_name(g), AS_name);
    in_list = isempty(st_keep) | ismember(T.cell_type, st_keep);
    if g == 1 && ~isempty(st_keep)
        dropped = unique(T.cell_type(~in_list)); not_scored = setdiff(st_keep, unique(T.cell_type));
        if ~isempty(dropped), fprintf('  %d scored supertypes are not in the supertype list and are left out: %s\n', numel(dropped), strjoin(dropped, ', ')); end
        if ~isempty(not_scored)
            warning('%d supertypes of the list have no scores (rerun activity_score.R with this list to include them): %s', ...
                    numel(not_scored), strjoin(not_scored(1:min(end, 10)), ', ') + AS_lib.ternary(numel(not_scored) > 10, ", ...", ""));
        end
    end
    n_excl = sum(in_list & ismember(T.cell, animal_cells));
    [T, im, info] = AS_lib.match_scores(T, M, st_keep, IEG_name(g));
    mt = M.meta(im, :); X = T{:, cellstr(AS_name)}; cond_i = mt.cond_i; replicate = mt.replicate;

    % Coverage (cells of the other A/P half count as not in the metadata)
    st_scored = unique(T.cell_type); in_st = ismember(M.meta.supertype, st_scored);
    no_cells  = setdiff(unique(M.meta.replicate), unique(replicate));
    if ~isempty(no_cells), warning('%s: replicates without scored cells: %s', IEG_name(g), strjoin(no_cells, ', ')); end
    cov_row = table(IEG_name(g), info.n_file, n_excl, info.n_missing + info.n_dropped - n_excl, info.n_mismatch, info.n_used, ...
                    sum(in_st), numel(st_scored), numel(no_cells), 'VariableNames', {'gene_set', 'n_cells_file', ...
                    'n_excluded_animals_cells', 'n_not_in_meta', 'n_supertype_mismatch', 'n_used', 'n_meta_cells_scored_supertypes', ...
                    'n_supertypes', 'n_replicates_without_cells'});
    for s = 1:nS, cov_row.("frac_scored_" + AS_name(s)) = sum(~isnan(X(:, s))) / sum(in_st); end

    % Units: clusters, then supertypes
    Uc = AS_lib.units(T, mt, M.tax, "cluster"); Us = AS_lib.units(T, mt, M.tax, "supertype");
    unit_key = [Uc.seed_key; Us.seed_key]; cells = [Uc.cells; Us.cells]; nU = numel(unit_key);
    is_cl = [true(numel(Uc.key), 1); false(numel(Us.key), 1)];
    ref_u = cell(nR, 1);
    for r = 1:nR, [~, ref_u{r}] = ismember(ref.unit_keys{r}, unit_key); end
    test_list = unique(cell2mat(cellfun(@(u, j) [u(:), repmat(j, numel(u), 1)], ref_u, num2cell(ref.pair), 'UniformOutput', false)), 'rows');
    test_list = test_list(test_list(:, 1) > 0, :);           % reference unit x contrast tests

    [SUB, target] = AS_lib.subsample_units(cells, replicate, unit_key, sub); nB = size(SUB, 2);
    if sub.rule ~= "none"
        n_all = cellfun(@numel, cells); n_kept = cellfun(@numel, SUB(:, 1)); [max_rep, n_rep] = deal(zeros(nU, 1));
        for u = 1:nU
            [~, ~, ia] = unique(replicate(cells{u})); k = accumarray(ia, 1); max_rep(u) = max([k; 0]); n_rep(u) = numel(k);
        end
        unit_type = repmat("supertype", nU, 1); unit_type(is_cl) = "cluster";
        sub_tab = [sub_tab; table(repmat(IEG_name(g), nU, 1), unit_key, unit_type, n_all, n_rep, max_rep, target, n_kept, ...
                   'VariableNames', {'gene_set', 'unit', 'unit_type', 'n_cells', 'n_replicates', 'max_cells_replicate', 'target', 'n_kept'})]; %#ok<AGROW>
        cov_row.frac_kept_subsample_cluster   = sum(n_kept(is_cl)) / sum(n_all(is_cl));
        cov_row.frac_kept_subsample_supertype = sum(n_kept(~is_cl)) / sum(n_all(~is_cl));
    end
    coverage = [coverage; cov_row]; %#ok<AGROW>

    for m = D.modes, V.(m) = struct('up', zeros(nU, nP, nS, numel(grids.(m))), 'dn', zeros(nU, nP, nS, numel(grids.(m)))); end
    Sd = cell(1, nB);
    for b = 1:nB
        Sb = struct();
        if ismember("animal_ttest", modes)
            Sb = animal_stats(SUB(:, b), cond_i, replicate, X, D.pairs, test_list, min_cells_replicate, min_n, bh_fam);
            for t = 1:numel(animal_grid)
                V.animal_ttest.up(:, :, :, t) = V.animal_ttest.up(:, :, :, t) + ...
                    (Sb.elig_rep_test & Sb.QA_r < animal_alpha & Sb.MD > 0 & Sb.GA > animal_grid(t));
                V.animal_ttest.dn(:, :, :, t) = V.animal_ttest.dn(:, :, :, t) + ...
                    (Sb.elig_rep_test & Sb.QA_l < animal_alpha & Sb.MD < 0 & Sb.GA < -animal_grid(t));
            end
        end
        if ismember("cell_original", modes)
            [up, dn] = original_stats(SUB(:, b), cond_i, X, is_cl, is_rank, test_list, D, thr_o, glass_grid, glass_supertype, thr_p_val);
            V.cell_original.up = V.cell_original.up + up; V.cell_original.dn = V.cell_original.dn + dn;
        end
        Sd{b} = Sb;
    end
    Gg = combine_draws(Sd); Gg.unit_key = unit_key; Gg.ref_u = ref_u;
    for m = D.modes
        Gg.up.(m) = V.(m).up > nB / 2; Gg.dn.(m) = V.(m).dn > nB / 2;
        Gg.fup.(m) = V.(m).up(:, :, :, grids.(m) == prims.(m)) / nB;
    end
    G{g} = Gg;
    fprintf('%s: %d cells, %d clusters, %d supertypes (%.0f s)\n', IEG_name(g), info.n_used, sum(is_cl), sum(~is_cl), toc(t0));
end

%% Calls and outcomes per reference row, metrics
calls = table(); metrics = table(); by_paradigm = table(); ref_tests = struct(); excluded = table();
for m = modes
    gr = grids.(m); nT = numel(gr);
    OUT = strings(nR, nG, nS, nT); CALL = OUT; STAT = nan(nR, nG, nS); rt = table();
    for g = 1:nG
        Gg = G{g};
        for s = 1:nS
            for r = 1:nR
                u = Gg.ref_u{r}; u = u(u > 0); j = ref.pair(r);
                UP = Gg.up.(m)(u, j, s, :); DN = Gg.dn.(m)(u, j, s, :);
                if m == "cell_original"                     % previous rules: no NT; rank scores count either direction
                    for t = 1:nT
                        up = any(UP(:, :, :, t)); dn = any(DN(:, :, :, t));
                        CALL(r, g, s, t) = call_label(up, dn);
                        if ref.effect(r) == 1, OUT(r, g, s, t) = AS_lib.ternary(up || (is_rank(s) && dn), "TP", "FN");
                        else, OUT(r, g, s, t) = AS_lib.ternary(up || dn, "FP", "TN"); end
                    end
                    continue
                end
                % animal_ttest. el: testable from the animal counts of all cells; sc: tested for this score
                el = Gg.elig_replicate(u, j); sc = Gg.elig_replicate_s(u, j, s); stat = Gg.GA(u, j, s);
                st = table(Gg.PA_r(u, j, s), Gg.QA_r(u, j, s), stat, Gg.dA(u, j, s), stat, ...
                           'VariableNames', {'p_up', 'q_up', 'effect', 'd_animal', 'row_stat'});
                k = numel(u);
                rt = [rt; table(repmat(IEG_name(g), k, 1), repmat(AS_name(s), k, 1), repmat(r, k, 1), repmat(ref.no(r), k, 1), ...
                                Gg.unit_key(u), repmat(pair_label(j), k, 1), Gg.n_t(u, j), Gg.n_c(u, j), Gg.sn_t(u, j, s), ...
                                Gg.sn_c(u, j, s), Gg.nAa_t(u, j), Gg.nAa_c(u, j), el, sc, 'VariableNames', {'gene_set', 'score', 'ref_row', ...
                                'ref_no', 'unit', 'contrast', 'n_test', 'n_ctrl', 'n_test_scored', 'n_ctrl_scored', 'nA_test', ...
                                'nA_ctrl', 'testable', 'scored'}), st, table(Gg.fup.(m)(u, j, s), 'VariableNames', {'frac_draws_up'})]; %#ok<AGROW>
                if isempty(u) || ~any(el), OUT(r, g, s, :) = "NT"; CALL(r, g, s, :) = "NT"; continue; end
                if ~any(sc)                                 % testable row, but no values of this score: not detected
                    CALL(r, g, s, :) = "NA"; STAT(r, g, s) = -Inf;
                    OUT(r, g, s, :) = outcome(ref.effect(r), false, false, fp_counts_down);
                    continue
                end
                sv = stat(sc); sv(isnan(sv)) = -Inf; STAT(r, g, s) = max(sv);
                for t = 1:nT
                    up = any(sc & UP(:, :, :, t)); dn = any(sc & DN(:, :, :, t));
                    CALL(r, g, s, t) = call_label(up, dn);
                    OUT(r, g, s, t) = outcome(ref.effect(r), up, dn, fp_counts_down);
                end
            end
        end
    end
    if m == "animal_ttest", ref_tests.(m) = rt; end

    % Evaluable rows: testable for every combination (same rows for all)
    is_nt     = reshape(OUT(:, :, :, 1) == "NT", nR, []);
    eval_rows = ~any(is_nt, 2);
    partial   = any(is_nt, 2) & ~all(is_nt, 2);
    if any(partial), warning('%s: rows %s are testable for some gene sets only; excluded', m, mat2str(find(partial)')); end
    for r = find(~eval_rows)'
        g_nt = find(squeeze(OUT(r, :, 1, 1)) == "NT"); Gg = G{g_nt(1)};
        u = Gg.ref_u{r}; j = ref.pair(r);
        if all(u == 0), why = "no scored cells in the listed units";
        else
            u = u(u > 0);
            why = "too few cells/replicates (test/control): " + strjoin(extractAfter(Gg.unit_key(u), ":") + " " + ...
                  Gg.n_t(u, j) + "/" + Gg.n_c(u, j) + " cells, " + Gg.nAa_t(u, j) + "/" + Gg.nAa_c(u, j) + " replicates", "; ");
        end
        if partial(r), why = "not testable in " + strjoin(IEG_name(g_nt), ", ") + " (" + why + ")"; end
        excluded = [excluded; table(m, r, ref.no(r), pair_label(j), ref.supertype(r), ref.cluster_str(r), ref.effect(r), why, ...
                    'VariableNames', {'mode', 'ref_row', 'ref_no', 'contrast', 'supertype', 'clusters', 'effect', 'reason'})]; %#ok<AGROW>
    end
    if any(~eval_rows)
        fprintf('%s: %d reference rows not testable (excluded):\n', m, sum(~eval_rows));
        disp(excluded(excluded.mode == m, {'ref_row', 'contrast', 'clusters', 'effect', 'reason'}));
    end

    % Metrics with bootstrap CIs (the same row resamples for every mode and threshold with the same rows);
    % best = unsupervised combination with the highest F1 (ties: MCC, then AUROC)
    y = ref.effect(eval_rows) == 1;
    for t = 1:nT
        pred = reshape(ismember(OUT(eval_rows, :, :, t), ["TP", "FP"]), sum(eval_rows), []);
        stat = reshape(STAT(eval_rows, :, :), sum(eval_rows), []);
        rng(1, 'twister'); [f1_b, auc_b] = bootstrap_metrics(pred, stat, y, n_boot);
        f1_pt = f1_score(pred, y); auc_pt = auroc(stat, y);
        cand = reshape(1:nG * nS, nG, nS); cand = cand(:, ~AS_supervised); cand = cand(:);
        auc_tb = auc_pt; auc_tb(isnan(auc_tb)) = 0;
        [~, ib] = max(f1_pt(cand) + 1e-6 * mcc_score(pred(:, cand), y) + 1e-9 * auc_tb(cand));
        best = cand(ib);
        diff_lo = prctile(f1_b(:, best) - f1_b, 2.5);
        no_auc = m == "cell_original";
        for g = 1:nG
            for s = 1:nS
                c = sub2ind([nG, nS], g, s);
                o = squeeze(OUT(:, g, s, t)); cl = squeeze(CALL(eval_rows, g, s, t));
                cnt = @(x) sum(o(eval_rows) == x);
                tp = cnt("TP"); fp = cnt("FP"); fn = cnt("FN"); tn = cnt("TN");
                metrics = [metrics; table(m, IEG_name(g), AS_name(s), AS_disp(s), AS_supervised(s), gr(t), gr(t) == prims.(m), ...
                    sum(eval_rows), tp, fp, fn, tn, sum(~eval_rows), safe_div(tp, tp + fp), safe_div(tp, tp + fn), ...
                    safe_div(tn, tn + fp), f1_pt(c), prctile(f1_b(:, c), 2.5), prctile(f1_b(:, c), 97.5), ...
                    mcc_score(pred(:, c), y), (safe_div(tp, tp + fn) + safe_div(tn, tn + fp)) / 2, ...
                    AS_lib.ternary(no_auc, NaN, auc_pt(c)), AS_lib.ternary(no_auc, NaN, prctile(auc_b(:, c), 2.5)), ...
                    AS_lib.ternary(no_auc, NaN, prctile(auc_b(:, c), 97.5)), 2 * sum(y) / (2 * sum(y) + sum(~y)), ...
                    c == best, ~AS_supervised(s) & diff_lo(c) <= 0, sum(cl == "DOWN" & ~y), sum(cl == "DOWN" & y), ...
                    sum(cl == "NA"), rules.(m)(t), ...
                    'VariableNames', {'mode', 'gene_set', 'score', 'score_label', 'supervised', 'threshold', 'primary', ...
                    'n_rows', 'TP', 'FP', 'FN', 'TN', 'NT', 'precision', 'recall', 'specificity', 'F1', 'F1_lo', 'F1_hi', ...
                    'MCC', 'BA', 'AUROC', 'AUROC_lo', 'AUROC_hi', 'baseline_F1', 'best', 'tied_with_best', ...
                    'n_DOWN_eff0', 'n_DOWN_eff1', 'n_not_scored', 'rule'})]; %#ok<AGROW>
                if gr(t) == prims.(m)
                    for pd = unique(ref.paradigm)'
                        k = ref.paradigm == pd & eval_rows;
                        by_paradigm = [by_paradigm; table(m, IEG_name(g), AS_name(s), pd, sum(k & o ~= "NT"), ...
                            sum(k & o == "TP"), sum(k & o == "FN"), sum(k & o == "FP"), sum(k & o == "TN"), sum(k & o == "NT"), ...
                            'VariableNames', {'mode', 'gene_set', 'score', 'paradigm', 'n_rows', 'TP', 'FN', 'FP', 'TN', 'NT'})]; %#ok<AGROW>
                    end
                end
                calls = [calls; table(repmat(m, nR, 1), repmat(IEG_name(g), nR, 1), repmat(AS_name(s), nR, 1), ...
                         repmat(gr(t), nR, 1), ref.row, ref.no, pair_label(ref.pair)', ref.supertype, ref.cluster_str, ref.effect, ...
                         squeeze(CALL(:, g, s, t)), o, squeeze(STAT(:, g, s)), repmat(rules.(m)(t), nR, 1), ...
                         'VariableNames', {'mode', 'gene_set', 'score', 'threshold', 'ref_row', 'ref_no', 'contrast', 'supertype', ...
                         'clusters', 'effect', 'call', 'outcome', 'row_stat', 'rule'})]; %#ok<AGROW>
            end
        end
    end
end

%% Save
if ~isfolder(out_dir), mkdir(out_dir); end
writetable(metrics, fullfile(out_dir, 'metrics.csv'));
writetable(by_paradigm, fullfile(out_dir, 'metrics_by_paradigm.csv'));
writetable(coverage, fullfile(out_dir, 'coverage.csv'));
writetable(excluded, fullfile(out_dir, 'excluded_rows.csv'));
excluded_animals = M.excluded_animals;
if ~isempty(M.exclude_ids), writetable(excluded_animals, fullfile(out_dir, 'excluded_animals.csv')); end
if sub.rule ~= "none", writetable(sub_tab, fullfile(out_dir, 'subsample_targets.csv')); end
for m = modes
    writetable(calls(calls.mode == m, :), fullfile(out_dir, "calls_" + m + ".csv"));
    if isfield(ref_tests, m), writetable(ref_tests.(m), fullfile(out_dir, "reference_tests_" + m + ".csv")); end
end
settings = struct('as_dir', as_dir, 'meta_file', meta_file, 'tax_file', tax_file, 'ref_file', ref_file, 'st_file', st_file, ...
    'out_dir', out_dir, 'ind_AP', ind_AP, 'rep_col', rep_col, 'type_label', type_label, ...
    'min_replicates', min_replicates, 'min_cells_replicate', min_cells_replicate, 'modes', modes, ...
    'primary_mode', primary_mode, 'glass_grid', glass_grid, ...
    'glass_primary', glass_primary, 'glass_supertype', glass_supertype, 'animal_grid', animal_grid, ...
    'animal_primary', animal_primary, 'animal_alpha', animal_alpha, 'animal_p_adjust', animal_p_adjust, ...
    'animal_bh_contrasts', bh_fam, ...
    'thr_num_cl', thr_num_cl, 'thr_num_st', thr_num_st, 'thr_num_b', thr_num_b, 'thr_p_val', thr_p_val, ...
    'fp_counts_down', fp_counts_down, 'n_boot', n_boot);
settings.exclude_ids = M.exclude_ids; settings.exclude_col = M.exclude_col; settings.subsample = sub;
save(fullfile(out_dir, 'AS_benchmark_results.mat'), 'ref', 'metrics', 'by_paradigm', 'calls', 'coverage', ...
     'ref_tests', 'excluded', 'excluded_animals', 'settings', 'IEG_name', 'AS_name', 'pair_label', 'sub_tab');

%% Summary and figures
Pm = sortrows(metrics(metrics.mode == primary_mode & metrics.primary, :), {'F1', 'MCC', 'AUROC'}, 'descend');
fprintf('\n%s, %s: %d evaluable rows (%d effect = 1, %d effect = 0), all-UP baseline F1 = %.3f\n', primary_mode, Pm.rule(1), ...
        Pm.n_rows(1), Pm.TP(1) + Pm.FN(1), Pm.TN(1) + Pm.FP(1), Pm.baseline_F1(1));
disp(Pm(1:min(12, height(Pm)), {'gene_set', 'score', 'F1', 'F1_lo', 'F1_hi', 'MCC', 'AUROC', 'TP', 'FP', 'FN', 'TN', 'best', 'tied_with_best'}));
AS_benchmark_figures(out_dir, [], [], "all");
fprintf('Results in %s\n', out_dir);

%% ------------------------------------------------------------------------------------------
function ref = read_reference(ref_file, tax, D)
% Reference rows (sheet Beh_ref_info): contrast, effect (0/1), supertype and cluster ids (none = supertype row)
ro = detectImportOptions(ref_file, 'Sheet', 'Beh_ref_info', 'VariableNamingRule', 'preserve', 'TextType', 'string');
need = ["Behavior_A", "Behavior_B", "effect", "supertype_id_label", "cluster_id"];
if any(~ismember(need, string(ro.VariableNames))), error('Reference sheet needs columns: %s', strjoin(need, ', ')); end
R0  = readtable(ref_file, setvartype(ro, 'cluster_id', 'string'));
R0  = R0(~isnan(double(R0{:, 1})), :);                       % rows numbered in the first column
ref = table((1:height(R0))', double(R0{:, 1}), string(R0.Behavior_A), string(R0.Behavior_B), double(R0.effect), ...
            string(R0.supertype_id_label), string(R0.cluster_id), ...
            'VariableNames', {'row', 'no', 'beh_A', 'beh_B', 'effect', 'supertype', 'cluster_str'});
[~, ref.pair] = ismember(ref.beh_A + " vs. " + ref.beh_B, D.pair_label);
if any(ref.pair == 0)
    error('Reference behaviors not in the planned contrasts: %s', strjoin(unique(ref.beh_A(ref.pair == 0) + " vs. " + ref.beh_B(ref.pair == 0)), '; '));
end
[ref.clusters, ref.unit_keys] = deal(cell(height(ref), 1));
for r = 1:height(ref)
    s = strtrim(split(ref.cluster_str(r), ","));
    s = s(~ismissing(s) & ~ismember(upper(s), ["", "NA", "NAN"]));
    ids = str2double(s);
    if any(isnan(ids)), error('Reference row %d (no %d): cannot parse cluster ids "%s"', r, ref.no(r), ref.cluster_str(r)); end
    ref.clusters{r} = ids(:)';
    [tf, loc] = ismember(ids, tax.cluster_id);
    if any(~tf), error('Reference row %d (no %d): cluster(s) %s not in the taxonomy', r, ref.no(r), mat2str(ids(~tf))); end
    bad = ids(tax.supertype_id_label(loc) ~= ref.supertype(r));
    if ~isempty(bad)
        warning('Reference row %d (no %d, %s): cluster(s) %s belong to %s, not %s; kept as listed', r, ref.no(r), ...
                D.pair_label(ref.pair(r)), mat2str(bad), strjoin(unique(tax.supertype_id_label(ismember(tax.cluster_id, bad))), ', '), ref.supertype(r));
    end
    if isempty(ids), ref.unit_keys{r} = "st:" + ref.supertype(r); else, ref.unit_keys{r} = "cl:" + string(ids(:)'); end
end
ref.paradigm = D.Paradigm(D.pairs(2, ref.pair))';
if any(~ismember(ref.effect, [0 1])), error('Reference effect must be 0 or 1 (rows %s)', mat2str(find(~ismember(ref.effect, [0 1]))')); end
for r1 = 1:height(ref)                                       % duplicate / contradictory rows
    for r2 = r1 + 1:height(ref)
        sh = intersect(ref.unit_keys{r1}, ref.unit_keys{r2});
        if ref.pair(r1) == ref.pair(r2) && ~isempty(sh)
            warning('Reference rows %d and %d share %s and %s (effect %d vs %d)', r1, r2, D.pair_label(ref.pair(r1)), strjoin(sh, ', '), ref.effect(r1), ref.effect(r2));
        end
    end
end
fprintf('Reference: %d rows (%d effect = 1, %d effect = 0)\n', height(ref), sum(ref.effect == 1), sum(ref.effect == 0));
end

function S = animal_stats(cells, cond_i, replicate, X, pairs, test_list, min_cells_replicate, min_n, bh_fam)
% Reference unit x contrast tests: cell numbers (n_*: all cells, sn_*: cells with a value of the score),
% animals with >= min_cells_replicate cells (nAa_*: all cells, elig_replicate: >= min_n per group;
% elig_replicate_s: the same on the cells with a value of the score), and one-sided t-tests on the animal
% means of each score; dA = mean difference in pooled-SD units, GA = Glass's delta on the cells of the
% animals tested. QA_r/QA_l: the p-values, BH-adjusted per direction within each unit over the contrasts
% bh_fam (all of them tested in the reference units; empty = no adjustment)
nU = numel(cells); nP = size(pairs, 2); nS = size(X, 2);
[S.n_t, S.n_c, S.nAa_t, S.nAa_c] = deal(zeros(nU, nP)); [S.sn_t, S.sn_c] = deal(zeros(nU, nP, nS));
[S.PA_r, S.PA_l, S.QA_r, S.QA_l, S.dA, S.MD, S.GA] = deal(nan(nU, nP, nS)); [S.elig_rep_test, S.elig_replicate_s] = deal(false(nU, nP, nS));
nr = @(r) AS_lib.replicate_counts(r, min_cells_replicate);
for u = unique(test_list(:, 1))'
    cu = cells{u}; js = union(test_list(test_list(:, 1) == u, 2)', bh_fam); ci = cond_i(cu); rp = replicate(cu);
    for j = js
        S.n_t(u, j) = sum(ci == pairs(2, j)); S.n_c(u, j) = sum(ci == pairs(1, j));
        S.nAa_t(u, j) = nr(rp(ci == pairs(2, j))); S.nAa_c(u, j) = nr(rp(ci == pairs(1, j)));
    end
    if isempty(cu), continue; end
    [~, ~, ia] = unique(rp);
    for s = 1:nS
        x = X(cu, s); ok = ~isnan(x); [mu, k, rc] = AS_lib.animal_means(x, rp, ci);
        use = k >= min_cells_replicate; keep = use(ia) & ok;
        for j = js
            vt = ci == pairs(2, j) & ok; vc = ci == pairs(1, j) & ok;
            S.sn_t(u, j, s) = sum(vt); S.sn_c(u, j, s) = sum(vc);
            S.elig_replicate_s(u, j, s) = nr(rp(vt)) >= min_n && nr(rp(vc)) >= min_n;
            [S.PA_r(u, j, s), S.PA_l(u, j, s), S.dA(u, j, s), S.MD(u, j, s), n1, n2] = ...
                AS_lib.animal_ttest(mu(use & rc == pairs(2, j)), mu(use & rc == pairs(1, j)), min_n);
            S.elig_rep_test(u, j, s) = n1 >= min_n && n2 >= min_n;
            if S.elig_rep_test(u, j, s), S.GA(u, j, s) = AS_lib.glass_delta(x(keep & ci == pairs(1, j)), x(keep & ci == pairs(2, j))); end
        end
        if ~isempty(bh_fam)                                   % BH per direction over the unit's tested family contrasts
            f = bh_fam(S.elig_rep_test(u, bh_fam, s));
            S.QA_r(u, f, s) = AS_lib.bh(S.PA_r(u, f, s)); S.QA_l(u, f, s) = AS_lib.bh(S.PA_l(u, f, s));
        end
    end
end
out = true(1, nP); out(bh_fam) = false;                       % contrasts outside the family: unadjusted
S.QA_r(:, out, :) = S.PA_r(:, out, :); S.QA_l(:, out, :) = S.PA_l(:, out, :);
S.elig_replicate = S.nAa_t >= min_n & S.nAa_c >= min_n;
end

function [up, dn] = original_stats(cells, cond_i, X, is_cl, is_rank, test_list, D, thr, glass_grid, glass_supertype, alpha)
% Previous rules in the reference units; calls per Glass's delta threshold (supertype units: glass_supertype)
nU = numel(cells); nP = size(D.pairs, 2); nS = size(X, 2); nT = numel(glass_grid);
[up, dn] = deal(false(nU, nP, nS, nT));
for u = unique(test_list(:, 1))'
    cu = cells{u}; js = unique(test_list(test_list(:, 1) == u, 2))';
    for s = 1:nS
        O = AS_lib.original_unit(X(cu, s), cond_i(cu), is_cl(u), is_rank(s), js, D, thr);
        for t = 1:nT
            [up(u, :, s, t), dn(u, :, s, t)] = AS_lib.original_calls(O, is_rank(s), AS_lib.ternary(is_cl(u), glass_grid(t), glass_supertype), alpha, true);
        end
    end
end
end

function S = combine_draws(Sd)
% One draw: as is; several: medians of the numbers, majority (more than half of the draws) of the flags
S = Sd{1};
if isscalar(Sd), return; end
for f = string(fieldnames(S))'
    X = cellfun(@(d) d.(f), Sd, 'UniformOutput', false);
    if islogical(S.(f)), k = max(ndims(X{1}), 2) + 1; S.(f) = mean(cat(k, X{:}), k) > 0.5;
    else, S.(f) = AS_lib.median_draws(X); end
end
end

function c = call_label(up, dn)
c = AS_lib.ternary(up, "UP", AS_lib.ternary(dn, "DOWN", "NS"));
end

function o = outcome(effect, up, dn, fp_counts_down)
if effect == 1, o = AS_lib.ternary(up, "TP", "FN");
else, o = AS_lib.ternary(up || (fp_counts_down && dn), "FP", "TN"); end
end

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
% AUROC of the row statistic (effect = 1 vs 0), ties count 1/2
a = nan(1, size(stat, 2)); np = sum(y); nn = sum(~y);
if np == 0 || nn == 0, return; end
for c = 1:size(stat, 2)
    r = tiedrank(stat(:, c));
    a(c) = (sum(r(y)) - np * (np + 1) / 2) / (np * nn);
end
end

function [f1_b, auc_b] = bootstrap_metrics(pred, stat, y, n_boot)
% Rows resampled within effect = 1 and effect = 0, paired across combinations
ip = find(y); in = find(~y); nC = size(pred, 2);
[f1_b, auc_b] = deal(nan(n_boot, nC));
for b = 1:n_boot
    i = [ip(randi(numel(ip), numel(ip), 1)); in(randi(numel(in), numel(in), 1))];
    f1_b(b, :) = f1_score(pred(i, :), y(i));
    auc_b(b, :) = auroc(stat(i, :), y(i));
end
end

function v = safe_div(a, b)
if b == 0, v = NaN; else, v = a / b; end
end
