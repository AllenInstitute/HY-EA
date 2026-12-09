function G = AS_mode_agreement(AS_name, opt)
% Agreement of the cell_original and animal_ttest calls of one score, per IEG set x Glass's delta threshold
% (see README.md). The metrics are those of AS_activity_compare (A = cell_original, B = animal_ttest), over
% the tests (cell type x contrast) that are testable in both modes.
%
%   o = {'level', "cluster", 'as_dir', ..., 'meta_file', ..., 'st_file', ..., 'min_cells_replicate', 3};
%   G = AS_mode_agreement("AS_PCA_all", 'activity', o, 'out_dir', "results/NN");
%   for s = ["AS_PCA_all", "AS_SCT_PCA_all", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"]
%       AS_mode_agreement(s, 'activity', o, 'out_dir', "results/NN");
%   end
%
% Each mode is run once with AS_activity at threshold 0 (every gene set); the calls at a threshold t are
% derived from it exactly: a call stays UP (DOWN) when Glass's delta > t (< -t) and becomes NS otherwise,
% since significance does not depend on t (not for subsampled runs, whose calls are majorities over draws:
% they are refused). AS_AUCell and AS_UCell have no effect-size cutoff in cell_original, so only threshold 0 is
% reported for them (the other columns are left empty).
%
% Options  thresholds  [0 0.25 0.5 0.75 1]
%          gene_sets   [] = the 8 of AS_lib.design (rows IEG-1 ... IEG-8, in that order)
%          activity    name-value options for AS_activity (as_dir, meta_file, st_file, level, min_cells_replicate,
%                      contrasts, roi_d, ...); gene_sets, save and plot are set here
%          results     instead of running AS_activity: {cell_original, animal_ttest} results at threshold 0
%                      (tables, result folders or all_results.csv), with every gene set
%          out_dir, tag  "" = no files; else <out_dir>/mode_agreement_<AS_name>[_<tag>]/ with jaccard.csv,
%                      frac_A_in_B.csv, frac_B_in_A.csv, agreement.csv (IEG set x threshold; empty = not
%                      computed or undefined, e.g. no call in either mode), long.csv (every metric and count)
%                      and the settings of both runs
% G        struct: long (one row per gene set x threshold), wide (struct of the four tables), settings

arguments
    AS_name (1, 1) string
    opt.thresholds (1, :) double {mustBeNonnegative} = [0 0.25 0.5 0.75 1]
    opt.gene_sets (1, :) string = strings(1, 0)
    opt.activity cell = {}
    opt.results cell = {}
    opt.out_dir (1, 1) string = ""
    opt.tag (1, 1) string = ""
end

D = AS_lib.design();
k = D.score_aliases(:, 1) == AS_name; if any(k), AS_name = D.score_aliases(k, 2); end
gs = unique(opt.gene_sets, 'stable'); if isempty(gs), gs = D.gene_sets; end
if ~all(ismember(gs, D.gene_sets)), error('gene_sets must be among the 8 IEG sets (%s)', strjoin(D.gene_sets, ', ')); end
modes = ["cell_original", "animal_ttest"];
is_rank = ismember(AS_name, D.rank_scores);
thr = unique(opt.thresholds);
thr_run = AS_lib.ternary(is_rank, thr(thr == 0), thr);        % thresholds reported for this score
if isempty(thr_run), error('%s: only threshold 0 is reported (no effect-size cutoff in cell_original); add 0 to thresholds', AS_name); end

% Calls of both modes at threshold 0
R0 = cell(1, 2); S0 = cell(1, 2);
for m = 1:2
    if isempty(opt.results)
        R0{m} = AS_activity(AS_name, modes(m), 0, opt.activity{:}, 'gene_sets', gs, 'save', false, 'plot', "none");
    else
        R0{m} = load_result(opt.results{m});
    end
    S0{m} = R0{m}.Properties.UserData;
    if string(S0{m}.mode) ~= modes(m) || S0{m}.threshold ~= 0 || string(S0{m}.AS_name) ~= AS_name
        error('results{%d} must be %s / %s at threshold 0 (it is %s / %s at %g)', m, AS_name, modes(m), ...
              string(S0{m}.AS_name), string(S0{m}.mode), S0{m}.threshold);
    end
    if S0{m}.subsample.draws > 1 && any(thr_run > 0)
        error('%s: a result that combines %d subsampled draws gives no exact calls at thresholds > 0 (run without subsampling, or use thresholds 0)', modes(m), S0{m}.subsample.draws);
    end
    miss = setdiff(gs, unique(string(R0{m}.gene_set)));
    if ~isempty(miss), error('%s result has no gene sets %s', modes(m), strjoin(miss, ', ')); end
end
if string(S0{1}.level) ~= string(S0{2}.level), error('The two results are at different levels (%s, %s)', string(S0{1}.level), string(S0{2}.level)); end

% Tests in both results (gene set x unit x contrast)
key = @(R) string(R.gene_set) + "|" + string(R.unit) + "|" + R.contrast_i;
[~, ia, ib] = intersect(key(R0{1}), key(R0{2}), 'stable');
if isempty(ia), error('The two results have no cell type x contrast tests in common'); end
A = R0{1}(ia, :); B = R0{2}(ib, :);
ga = string(A.gene_set);

% Metrics per gene set x threshold
rows = {};
for g = gs
    in = ga == g; ig = find(D.gene_sets == g, 1);
    for t = thr_run
        ca = derive(string(A.call(in)), A.effect(in), t, is_rank);   % cell_original
        cb = derive(string(B.call(in)), B.effect(in), t, false);     % animal_ttest (Glass's delta > t)
        both = ca ~= "NT" & cb ~= "NT"; a = ca(both); b = cb(both);
        sa = a ~= "NS"; sb = b ~= "NS";
        n_same = sum(sa & sb & a == b); n_any = sum(sa | sb);
        po = mean(a == b); pe = sum(arrayfun(@(v) mean(a == v) * mean(b == v), ["UP", "DOWN", "NS"]));
        kap = NaN; if any(both) && pe < 1, kap = (po - pe) / (1 - pe); end
        rows(end + 1, :) = {AS_name, "IEG-" + ig, g, t, sum(both), sum(sa), sum(sb), n_same, sum(sa & sb & a ~= b), n_any, ...
                            sum(ca ~= "NT" & ca ~= "NS" & cb == "NT"), sum(cb ~= "NT" & cb ~= "NS" & ca == "NT"), ...
                            n_same / n_any, n_same / sum(sa), n_same / sum(sb), po, kap}; %#ok<AGROW>
    end
end
L = cell2table(rows, 'VariableNames', {'AS_name', 'IEG', 'gene_set', 'threshold', 'n_both_testable', 'n_sig_A', 'n_sig_B', ...
               'n_same_sig', 'n_opposite', 'n_any_sig', 'n_sig_A_NT_B', 'n_sig_B_NT_A', 'jaccard', 'frac_A_in_B', ...
               'frac_B_in_A', 'agreement', 'kappa'});

% Wide tables for the heatmaps: IEG set x threshold (empty = not computed)
lab = arrayfun(@(g) "IEG-" + find(D.gene_sets == g, 1) + " " + g, gs)';
W = struct();
for f = ["jaccard", "frac_A_in_B", "frac_B_in_A", "agreement"]
    M = nan(numel(gs), numel(thr));
    for i = 1:height(L), M(gs == L.gene_set(i), thr == L.threshold(i)) = L.(f)(i); end
    W.(f) = [table(lab, 'VariableNames', {'IEG_set'}), array2table(M, 'VariableNames', cellstr(compose("%g", thr)))];
end

G = struct('long', L, 'wide', W, 'settings', struct('cell_original', S0{1}, 'animal_ttest', S0{2}));
if strlength(opt.out_dir) > 0
    od = fullfile(opt.out_dir, "mode_agreement_" + AS_name + AS_lib.ternary(strlength(opt.tag) > 0, "_" + opt.tag, ""));
    if ~isfolder(od), mkdir(od); end
    for f = string(fieldnames(W))', write_blank(W.(f), fullfile(od, f + ".csv")); end
    write_blank(L, fullfile(od, "long.csv"));
    for m = 1:2, AS_lib.write_json(fullfile(od, "settings_" + modes(m) + ".json"), S0{m}); end
    fprintf('Tables in %s\n', od);
end
fprintf('%s: Jaccard of cell_original vs animal_ttest calls (rows IEG sets, columns Glass''s delta %s)\n', AS_name, strjoin(compose("%g", thr), ", "));
disp(W.jaccard);
end

%% ------------------------------------------------------------------------------------------
function c = derive(c, e, t, fixed)
% Calls at threshold t from the calls at threshold 0 (rank scores in cell_original: unchanged)
if fixed, return; end
c(c == "UP" & ~(e > t)) = "NS"; c(c == "DOWN" & ~(e < -t)) = "NS";
end

function write_blank(T, f)
% CSV with empty cells for NaN (read as missing values by Prism and spreadsheets)
C = table2cell(T); C(cellfun(@(v) isnumeric(v) && isscalar(v) && isnan(v), C)) = {[]};
writecell([T.Properties.VariableNames; C], f);
end

function R = load_result(x)
% AS_activity table, or all_results.csv (or its folder) with settings.json next to it
if istable(x), R = x; return; end
f = string(x); if isfolder(f), f = fullfile(f, "all_results.csv"); end
js = fullfile(fileparts(f), "settings.json");
if ~isfile(f) || ~isfile(js), error('Not an AS_activity result (all_results.csv and settings.json): %s', x); end
o = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
o = setvartype(o, intersect({'gene_set', 'unit', 'call'}, o.VariableNames), 'string');
R = readtable(f, o); R.Properties.UserData = jsondecode(fileread(js));
end
