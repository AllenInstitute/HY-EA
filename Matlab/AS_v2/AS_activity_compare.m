function C = AS_activity_compare(inputs, opt)
% Agreement of AS_activity results test by test: items (input x gene set) compared in pairs (see README.md).
%
%   C = AS_activity_compare({R_orig, R_animal});                    % per gene set: input 1 vs input 2
%   C = AS_activity_compare(["dir_orig", "dir_animal_p05", "dir_animal_p01"], 'out_dir', "results", 'tag', "noSCT");
%   C = AS_activity_compare(["dir_rPRG_T_rPRG_H", "dir_rPRG_T_rPRG_H_IEG_Kim"]);  % folders with different gene sets
%   C = AS_activity_compare(R, 'gene_sets', ["rPRG_T_rPRG_H", "IEG_Kim"]);         % gene sets of one result
%
% inputs   AS_activity tables, result folders or all_results.csv paths (cell or string array, or one)
% Options
%   labels        one per input (default: the settings label)
%   gene_sets     [] = the gene sets in every input; if the inputs share none, each input's own gene sets
%   pairs         "auto" (same_gene_set if every item has one with its gene set in another input, else
%                 across_inputs; all for one input) |
%                 "same_gene_set" (items of different inputs with the same gene set) |
%                 "across_inputs" (items of different inputs, whatever their gene sets) | "all"
%   contrasts     [] = all
%   out_dir, tag  "" = no files; else files in <out_dir>/compare[_<tag>]/
%   detail        "auto" (per-pair figures when <= 8 pairs) | true | false
%   units         cell types of the agreement maps ([] = those with a significant call)
%   max_units     80
%   show          [] = only when not saving
%   keep_figures  false (figures are closed after saving unless shown)
% C        struct: items, pairwise, by_contrast, tests (per test, with its class), calls (wide, one column pair per
%          item), confusion, fig. Files: items, pairwise, pairwise_by_contrast, pair_tests, calls_wide, confusion
%          (.csv), pairwise_summary, sig_counts and pair<k>_classes / _effects / _map (.png/.pdf)

arguments
    inputs
    opt.labels (1, :) string = strings(1, 0)
    opt.gene_sets (1, :) string = strings(1, 0)
    opt.pairs (1, 1) string {mustBeMember(opt.pairs, ["auto", "same_gene_set", "across_inputs", "all"])} = "auto"
    opt.contrasts = []
    opt.out_dir (1, 1) string = ""
    opt.tag (1, 1) string = ""
    opt.detail = "auto"
    opt.units = []
    opt.max_units (1, 1) double {mustBePositive, mustBeInteger} = 80
    opt.show {mustBeScalarOrEmpty, mustBeNumericOrLogical} = []
    opt.keep_figures (1, 1) logical = false
end

%% Inputs
D = AS_lib.design();
if istable(inputs) || ischar(inputs) || (isstring(inputs) && isscalar(inputs)), inputs = {inputs}; end
if isstring(inputs), inputs = cellstr(inputs); end
if ~iscell(inputs) || isempty(inputs), error('inputs: give AS_activity tables, result folders or all_results.csv paths (a cell array, or one)'); end
nIn = numel(inputs); Rs = cell(nIn, 1); In = table((1:nIn)', strings(nIn, 1), 'VariableNames', {'input', 'label'});
for i = 1:nIn
    [Rs{i}, S, src] = load_results(inputs{i}, i);
    for f = ["label", "AS_name", "mode", "level", "threshold", "rule", "effect_type", "subsample"], In.(f)(i) = S.(f); end
    In.source(i) = src;
end
if ~isempty(opt.labels)
    if numel(opt.labels) ~= nIn, error('labels: give one per input (%d given, %d inputs)', numel(opt.labels), nIn); end
    In.label = opt.labels(:);
end
% Gene sets of each input: those in every input; if the inputs share none, each input's own; or those in gene_sets
gs_in = cellfun(@(R) unique(R.gene_set(:), 'stable'), Rs, 'UniformOutput', false);
if isempty(opt.gene_sets)
    gsel = gs_in{1}; for i = 2:nIn, gsel = intersect(gsel, gs_in{i}, 'stable'); end
    if isempty(gsel)
        gs_use = gs_in;
        fprintf('The inputs share no gene set: each input is compared with its own gene sets\n');
    else
        gs_use = repmat({gsel}, nIn, 1);
        other = setdiff(unique(vertcat(gs_in{:})), gsel);
        if ~isempty(other), warning('Gene sets not in every input are left out: %s', strjoin(other(:)', ', ')); end
    end
else
    want = unique(opt.gene_sets(:), 'stable'); all_gs = unique(vertcat(gs_in{:}));
    none = setdiff(want, all_gs, 'stable');
    if ~isempty(none), error('No input has gene set %s (the inputs have: %s)', strjoin(none(:)', ', '), strjoin(all_gs(:)', ', ')); end
    gs_use = cellfun(@(g) intersect(want, g, 'stable'), gs_in, 'UniformOutput', false);
    for i = 1:nIn
        if isempty(gs_use{i})
            error('Input %d (%s) has none of the gene sets %s (it has: %s)', i, In.label(i), strjoin(want(:)', ', '), strjoin(gs_in{i}(:)', ', '));
        end
        miss = setdiff(want, gs_in{i}, 'stable');
        if ~isempty(miss), warning('Input %d (%s) has no gene set %s; its other gene sets are compared', i, In.label(i), strjoin(miss(:)', ', ')); end
    end
end
in_k = repelem((1:nIn)', cellfun(@numel, gs_use)); in_k = in_k(:); gs_k = vertcat(gs_use{:}); nI = numel(in_k);   % items: input x gene set
gsel = unique(gs_k, 'stable'); nG = numel(gsel);

% Labels: inputs with the same label that share a gene set get an extra field (their items would be identical)
dup = false(nIn, 1);
for i = 1:nIn
    for j = setdiff(1:nIn, i), dup(i) = dup(i) || (In.label(i) == In.label(j) && ~isempty(intersect(gs_use{i}, gs_use{j}))); end
end
In.label(dup) = In.label(dup) + " | input " + find(dup);     % own field (not merged into the level)
if nIn > 1 && all(In.label == In.label(1))                    % inputs that differ only in their gene sets
    short = strings(nIn, 1); common = split(In.label(1), " | ")';
else
    [short, common] = short_labels(In.label);
end

% Contrasts
if ~isempty(opt.contrasts)
    js = AS_lib.parse_contrasts(opt.contrasts, D);
    have = unique(cell2mat(cellfun(@(R) R.contrast_i, Rs, 'UniformOutput', false)));
    if ~any(ismember(js, have)), error('None of the requested contrasts are in the inputs. Available: %s', strjoin(D.pair_label(have), '; ')); end
    if any(~ismember(js, have)), warning('Contrasts not in the inputs are skipped: %s', strjoin(string(js(~ismember(js, have))), ', ')); end
    for i = 1:nIn, Rs{i} = Rs{i}(ismember(Rs{i}.contrast_i, js), :); end
end
cl2st = table();                                              % cluster -> supertype, for supertype-level maps
for i = find(In.level == "cluster")', cl2st = [cl2st; Rs{i}(:, {'cluster_id', 'unit_label', 'supertype'})]; end %#ok<AGROW>
if ~isempty(cl2st), [~, ia] = unique(cl2st.cluster_id); cl2st = cl2st(ia, :); end

%% Items (input x gene set) and pairs
X = cell(nI, 1);
for k = 1:nI
    X{k} = Rs{in_k(k)}(Rs{in_k(k)}.gene_set == gs_k(k), :);
    if height(unique(X{k}(:, {'unit', 'contrast_i'}))) < height(X{k})
        error('Input %d (%s), %s: duplicated cell type x contrast rows (several runs in one table?)', in_k(k), In.label(in_k(k)), gs_k(k));
    end
end
show_in = nIn > 1 && any(strlength(short) > 0);              % names: input (if the labels differ), gene set
parts = [AS_lib.ternary(show_in, short(in_k), strings(nI, 0)), AS_lib.ternary(nG > 1 || ~show_in, gs_k, strings(nI, 0))];
items = [table((1:nI)', 'VariableNames', {'item'}), In(in_k, 1:2), table(gs_k, join(parts, " / ", 2), 'VariableNames', {'gene_set', 'name'}), ...
         In(in_k, 3:end)];
for k = 1:nI
    c = X{k}.call; items.n_units(k) = numel(unique(X{k}.unit)); items.n_tests(k) = numel(c);
    for v = ["UP", "DOWN", "NS", "NT"], items.("n_" + v)(k) = sum(c == v); end
end
items = movevars(items, 'source', 'After', width(items));
ctx = AS_lib.ternary(nIn == 1, In.label(1), strjoin(common, " | "));
if nG == 1, ctx = strjoin([ctx(strlength(ctx) > 0), gsel'], " / "); end

if nI < 2
    if isempty(opt.gene_sets), error('Only one item (one input with one gene set) to compare: give two or more inputs, or an input with two or more gene sets'); end
    error('Only one item (one input, one gene set selected) to compare: name two or more gene sets in gene_sets (or leave it out), or give two or more inputs');
end
pair_mode = opt.pairs;
if pair_mode == "auto"                                        % same gene set if every item has a partner, else across inputs
    partner = arrayfun(@(k) any(gs_k == gs_k(k) & in_k ~= in_k(k)), (1:nI)');
    pair_mode = AS_lib.ternary(nIn == 1, "all", AS_lib.ternary(all(partner), "same_gene_set", "across_inputs"));
end
pairs = item_pairs(pair_mode, gs_k, in_k, gsel);
if opt.pairs == "auto" && pair_mode == "same_gene_set" && all(items.level(pairs(:, 1)) ~= items.level(pairs(:, 2)))
    pair_mode = "across_inputs"; pairs = item_pairs(pair_mode, gs_k, in_k, gsel);   % same gene sets only across levels
end
lone = setdiff(1:nI, pairs(:));                               % items in no pair (before the level check, which warns itself)
if ~isempty(lone) && ~isempty(pairs)
    warning('%d items are in no pair (no other input has their gene set): %s; pairs "across_inputs" compares them too', ...
            numel(lone), strjoin(items.name(lone)', ', '));
end
mixed = items.level(pairs(:, 1)) ~= items.level(pairs(:, 2));
if any(mixed), warning('%d pairs of items at different levels (cluster vs supertype) are not compared', sum(mixed)); end
pairs = pairs(~mixed, :); nPr = size(pairs, 1);
if nPr == 0
    if pair_mode ~= "all" && nIn == 1, error('pairs "%s" needs two or more inputs; use pairs "all" (or "auto") to compare the gene sets of one input', pair_mode); end
    if pair_mode == "same_gene_set" && ~any(mixed), error('pairs "same_gene_set": no gene set is in two or more inputs; use pairs "across_inputs" (or "auto")'); end
    error('No pairs of items at the same level to compare');
end

%% Pairwise agreement
[PW, BC, TT, conf] = deal(cell(nPr, 1)); calls = ["UP", "DOWN", "NS", "NT"];
fprintf('\nAS_activity_compare: %d inputs, %d items, %d pairs (%s)%s\n', nIn, nI, nPr, pair_mode + AS_lib.ternary(opt.pairs == "auto", ", auto", ""), ...
        AS_lib.ternary(strlength(ctx) > 0, "; " + ctx, ""));
for p = 1:nPr
    a = pairs(p, 1); b = pairs(p, 2);
    A = renamevars(X{a}(:, {'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast', 'call', 'effect', 'p', 'q'}), ...
                   {'call', 'effect', 'p', 'q'}, {'call_A', 'effect_A', 'p_A', 'q_A'});
    B = renamevars(X{b}(:, {'unit', 'contrast_i', 'call', 'effect', 'p', 'q'}), {'call', 'effect', 'p', 'q'}, {'call_B', 'effect_B', 'p_B', 'q_B'});
    T = innerjoin(A, B, 'Keys', {'unit', 'contrast_i'});
    n_out = height(A) + height(B) - 2 * height(T);
    if n_out > 0, warning('pair %d: %d tests are in only one of the two items (other cell types or contrasts); left out', p, n_out); end
    if height(T) == 0, error('pair %d (%s vs %s): no common cell type x contrast tests', p, items.name(a), items.name(b)); end
    T.class = classify(T.call_A, T.call_B);
    T = sortrows(T(:, {'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast', 'call_A', 'call_B', 'class', ...
                       'effect_A', 'effect_B', 'p_A', 'p_B', 'q_A', 'q_B'}), {'contrast_i', 'cluster_id', 'unit'});
    id = table(p, a, b, in_k(a), in_k(b), items.name(a), items.name(b), gs_k(a), gs_k(b), items.level(a), 'VariableNames', ...
               {'pair', 'item_A', 'item_B', 'input_A', 'input_B', 'name_A', 'name_B', 'gene_set_A', 'gene_set_B', 'level'});
    PW{p} = [id, agreement_stats(T)];
    cons = unique(T.contrast_i); BC{p} = table();
    for j = cons', BC{p} = [BC{p}; id, table(j, T.contrast(find(T.contrast_i == j, 1)), 'VariableNames', {'contrast_i', 'contrast'}), ...
                           agreement_stats(T(T.contrast_i == j, :))]; end
    TT{p} = [table(repmat(p, height(T), 1), repmat(gs_k(a), height(T), 1), repmat(gs_k(b), height(T), 1), ...
                   'VariableNames', {'pair', 'gene_set_A', 'gene_set_B'}), T];
    M = zeros(4); for r = 1:4, for c = 1:4, M(r, c) = sum(T.call_A == calls(r) & T.call_B == calls(c)); end, end
    conf{p} = array2table(M, 'RowNames', cellstr("A_" + calls), 'VariableNames', cellstr("B_" + calls));
    o = PW{p};
    fprintf(['  pair %d: %s vs %s (%s): %d testable by both (NT in A only %d, B only %d, both %d); significant A %d, B %d, ' ...
             'same %d, opposite %d; agreement %s, kappa %s, rho %s\n'], p, o.name_A, o.name_B, o.level, o.n_both_testable, ...
            o.n_NT_A_only, o.n_NT_B_only, o.n_NT_both, o.n_sig_A, o.n_sig_B, o.n_same_sig, o.n_opposite, pct(o.agreement), num(o.kappa), num(o.rho));
end
C = struct('items', items, 'pairwise', vertcat(PW{:}), 'by_contrast', vertcat(BC{:}), 'tests', vertcat(TT{:}), ...
           'calls', wide_calls(X, items.level), 'confusion', {conf}, 'fig', []);

%% Figures
show = opt.show; if isempty(show), show = strlength(opt.out_dir) == 0; end
detail = opt.detail;
if (isstring(detail) || ischar(detail)) && isscalar(string(detail)) && string(detail) == "auto", detail = nPr <= 8;
elseif ~((islogical(detail) || isnumeric(detail)) && isscalar(detail)), error('detail must be "auto", true or false');
end
F = struct('summary', summary_figure(C.pairwise, pair_mode, short, gsel, ctx, show), ...
           'sig_counts', counts_figure(X, items, ctx, show), 'pairs', struct('classes', {}, 'effects', {}, 'map', {}));
if detail
    for p = 1:nPr
        T = TT{p}; o = C.pairwise(p, :);
        ttl = [sprintf("Pair %d (%s level)%s", p, o.level, AS_lib.ternary(strlength(ctx) > 0, ": " + ctx, "")), ...
               "A = " + o.name_A + ";  B = " + o.name_B];
        F.pairs(p).classes = classes_figure(T, BC{p}, o, ttl, show);
        F.pairs(p).effects = effects_figure(T, o, items.effect_type(pairs(p, :)), ttl, show);
        [uk, note] = map_units(T, opt.units, opt.max_units, o.level, cl2st);
        if isempty(uk), warning('pair %d: no cell types to map (no significant calls, or none of the requested cell types)', p); F.pairs(p).map = [];
        else, F.pairs(p).map = map_figure(T, uk, [ttl(1) + note, ttl(2)], show); end
    end
end
C.fig = F;

%% Files
if strlength(opt.out_dir) > 0
    od = fullfile(opt.out_dir, "compare" + AS_lib.ternary(strlength(opt.tag) > 0, "_" + opt.tag, ""));
    if ~isfolder(od), mkdir(od); end
    old = dir(od); old = old(~cellfun(@isempty, regexp({old.name}, '^pair\d+_(classes|effects|map)\.(png|pdf)$', 'once')));
    for f = old', delete(fullfile(od, f.name)); end            % figures of an earlier run
    writetable(items, fullfile(od, "items.csv")); writetable(C.pairwise, fullfile(od, "pairwise.csv"));
    writetable(C.by_contrast, fullfile(od, "pairwise_by_contrast.csv")); writetable(C.tests, fullfile(od, "pair_tests.csv"));
    writetable(C.calls, fullfile(od, "calls_wide.csv"));
    CF = cellfun(@(M, p) [table(repmat(p, 4, 1), calls', 'VariableNames', {'pair', 'call_A'}), rmrows(M)], conf, num2cell((1:nPr)'), 'UniformOutput', false);
    writetable(vertcat(CF{:}), fullfile(od, "confusion.csv"));
    save_fig(F.summary, fullfile(od, "pairwise_summary")); save_fig(F.sig_counts, fullfile(od, "sig_counts"));
    for p = 1:numel(F.pairs)
        for t = ["classes", "effects", "map"]
            if ~isempty(F.pairs(p).(t)), save_fig(F.pairs(p).(t), fullfile(od, sprintf('pair%d_%s', p, t))); end
        end
    end
    fprintf('Tables and figures in %s\n', od);
    if ~show && ~opt.keep_figures
        h = [F.summary, F.sig_counts]; for p = 1:numel(F.pairs), h = [h, F.pairs(p).classes, F.pairs(p).effects, F.pairs(p).map]; end %#ok<AGROW>
        close(h); C.fig = [];
    end
end
end

%% ------------------------------------------------------------------------------------------
function [R, S, src] = load_results(x, i)
% AS_activity table, or all_results.csv (or its folder) with settings.json next to it
src = "table";
if istable(x)
    R = x; S = R.Properties.UserData;
else
    if ~(ischar(x) || (isstring(x) && isscalar(x))), error('Input %d: give an AS_activity table, a result folder or an all_results.csv path', i); end
    f = string(x); if isfolder(f), f = fullfile(f, "all_results.csv"); end
    if ~isfile(f), error('Input %d: not found: %s', i, f); end
    js = fullfile(fileparts(f), "settings.json");
    if ~isfile(js), error('Input %d: no settings.json next to %s', i, f); end
    o = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    o = setvartype(o, cellstr(intersect(["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], string(o.VariableNames))), 'string');
    R = readtable(f, o); S = jsondecode(fileread(js)); src = fileparts(f);
end
need = ["gene_set", "unit", "cluster_id", "unit_label", "supertype", "contrast_i", "contrast", "effect", "p", "q", "call"];
miss = setdiff(need, string(R.Properties.VariableNames));
if ~isempty(miss), error('Input %d lacks columns %s (not an AS_activity result?)', i, strjoin(miss, ', ')); end
fs = ["label", "AS_name", "mode", "level", "threshold", "rule", "effect_type"];
if ~isstruct(S) || ~all(isfield(S, fs)), error('Input %d has no AS_activity settings (R.Properties.UserData or settings.json)', i); end
for v = fs(fs ~= "threshold"), S.(v) = string(S.(v)); end
S.subsample = sub_label(S);
if height(R) == 0, error('Input %d has no rows', i); end
for v = ["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], R.(v) = string(R.(v)); end
end

function pairs = item_pairs(mode, gs_k, in_k, gsel)
% Pairs of items (rows: item A, item B) for pairs mode same_gene_set, across_inputs or all
pairs = zeros(0, 2); nI = numel(in_k);
switch mode
    case "same_gene_set"
        for g = gsel', kk = find(gs_k == g); if numel(kk) > 1, pairs = [pairs; nchoosek(kk, 2)]; end, end %#ok<AGROW>
    case "across_inputs"
        pairs = nchoosek(1:nI, 2); pairs = pairs(in_k(pairs(:, 1)) ~= in_k(pairs(:, 2)), :);
    otherwise
        pairs = nchoosek(1:nI, 2);
end
end

function t = sub_label(S)
% subsampling label of the settings ("none" without subsampling)
t = "none"; if ~isfield(S, 'subsample'), return; end
s = S.subsample;
if isstruct(s) && isfield(s, 'label'), t = string(s.label); elseif isstring(s) || ischar(s), t = string(s); end
end

function [s, common] = short_labels(lab)
% Labels without the " | " fields that every input shares (common = those fields); the full labels if that would
% merge different labels (equal labels stay equal: those inputs differ in their gene sets)
parts = arrayfun(@(l) split(l, " | ")', lab, 'UniformOutput', false);
common = parts{1}; for i = 2:numel(parts), common = intersect(common, parts{i}, 'stable'); end
s = string(cellfun(@(q) strjoin(setdiff(q, common, 'stable'), " | "), parts, 'UniformOutput', false));
if isscalar(lab) || any(strlength(s) == 0) || numel(unique(s)) < numel(unique(lab)), s = lab; common = strings(1, 0); end
end

function cls = classify(a, b)
% Class of each test from the two calls
sig = @(x) x == "UP" | x == "DOWN";
cls = strings(size(a)); nt_a = a == "NT"; nt_b = b == "NT"; t = ~nt_a & ~nt_b;
cls(nt_a & nt_b) = "NT both"; cls(nt_a & ~nt_b) = "NT A"; cls(~nt_a & nt_b) = "NT B";
cls(t & a == b & sig(a)) = "both " + a(t & a == b & sig(a)); cls(t & a == "NS" & b == "NS") = "both n.s.";
k = t & sig(a) & b == "NS"; cls(k) = "A only " + a(k);
k = t & a == "NS" & sig(b); cls(k) = "B only " + b(k);
cls(t & sig(a) & sig(b) & a ~= b) = "opposite";
end

function M = agreement_stats(T)
% Agreement of calls A and B over the tests testable by both (neither NT)
sig = @(x) x == "UP" | x == "DOWN";
ntA = T.call_A == "NT"; ntB = T.call_B == "NT"; t = ~ntA & ~ntB; a = T.call_A(t); b = T.call_B(t); n = sum(t);
sa = sig(a); sb = sig(b); same = sa & a == b;
M = table(n, sum(ntA & ~ntB), sum(~ntA & ntB), sum(ntA & ntB), sum(sa), sum(sb), sum(same), sum(sa & sb & a ~= b), sum(sa | sb), ...
          'VariableNames', {'n_both_testable', 'n_NT_A_only', 'n_NT_B_only', 'n_NT_both', 'n_sig_A', 'n_sig_B', 'n_same_sig', 'n_opposite', 'n_any_sig'});
M.frac_A_in_B = ratio(M.n_same_sig, M.n_sig_A); M.frac_B_in_A = ratio(M.n_same_sig, M.n_sig_B);
M.jaccard = ratio(M.n_same_sig, M.n_any_sig); M.agreement = ratio(sum(a == b), n);
pe = sum(arrayfun(@(c) mean(a == c) * mean(b == c), ["UP", "DOWN", "NS"]));
M.kappa = NaN; if n > 0 && pe < 1, M.kappa = (M.agreement - pe) / (1 - pe); end
e1 = T.effect_A(t); e2 = T.effect_B(t); f = isfinite(e1) & isfinite(e2);
M.rho = NaN; if sum(f) >= 3, M.rho = corr(e1(f), e2(f), 'Type', 'Spearman'); end
M.n_sig_A_NT_B = sum(sig(T.call_A) & ntB); M.n_sig_B_NT_A = sum(sig(T.call_B) & ntA);
for c = ["UP", "DOWN"], M.("n_both_" + c) = sum(a == c & b == c); end
M.n_both_NS = sum(a == "NS" & b == "NS");
for c = ["UP", "DOWN"], M.("n_A_only_" + c) = sum(a == c & b == "NS"); end
for c = ["UP", "DOWN"], M.("n_B_only_" + c) = sum(a == "NS" & b == c); end
end

function r = ratio(x, n)
r = NaN; if n > 0, r = x / n; end
end

function W = wide_calls(X, level_k)
% level x unit x contrast; call_<k> and effect_<k> of item k ("" / NaN = not in item k)
K = cellfun(@(Y, k) [table(repmat(level_k(k), height(Y), 1), 'VariableNames', {'level'}), ...
                     Y(:, {'unit', 'cluster_id', 'unit_label', 'supertype', 'contrast_i', 'contrast'})], X, num2cell((1:numel(X))'), 'UniformOutput', false);
key = cellfun(@(Z) Z.level + "|" + Z.unit + "|" + Z.contrast_i, K, 'UniformOutput', false);
[kk, ia] = unique(vertcat(key{:}), 'stable'); W = vertcat(K{:}); W = W(ia, :);
for k = 1:numel(X)
    [~, loc] = ismember(key{k}, kk);
    W.("call_" + k) = strings(height(W), 1); W.("effect_" + k) = nan(height(W), 1);
    W.("call_" + k)(loc) = X{k}.call; W.("effect_" + k)(loc) = X{k}.effect;
end
W = sortrows(W, {'level', 'cluster_id', 'unit', 'contrast_i'});
end

function [uk, note] = map_units(T, units, max_units, level, cl2st)
% Cell types of the agreement map: the requested ones, or those with a significant call (when more than max_units:
% those with the most shared calls), in cell-type order
[~, ia] = unique(T.unit, 'stable'); uk = T(ia, {'unit', 'cluster_id', 'unit_label', 'supertype'}); note = "";
if isempty(units)
    sA = ismember(T.call_A, ["UP", "DOWN"]); sB = ismember(T.call_B, ["UP", "DOWN"]);
    [gu, ~, gi] = unique(T.unit);
    score = 1e3 * accumarray(gi, sA & T.call_A == T.call_B) + accumarray(gi, sA | sB);
    gu = gu(score > 0); score = score(score > 0);
    if numel(gu) > max_units
        [~, o] = sort(score, 'descend');
        note = sprintf('; %d of %d cell types with a significant call (those with the most shared calls)', max_units, numel(gu)); gu = gu(o(1:max_units));
    end
    uk = sortrows(uk(ismember(uk.unit, gu), :), {'cluster_id', 'unit'}); return
end
u = units; if ~isnumeric(u), u = string(u); end
if level == "supertype" && (isnumeric(u) || (~isempty(cl2st) && all(ismember(u, cl2st.unit_label))))   % clusters -> their supertypes
    if isempty(cl2st), warning('supertype level: cluster ids need cluster-level results among the inputs'); uk = uk([], :); return; end
    if isnumeric(u), [~, o] = ismember(u(:), cl2st.cluster_id); else, [~, o] = ismember(u(:), cl2st.unit_label); end
    u = unique(cl2st.supertype(o(o > 0)), 'stable');
end
sel = [];
for v = u(:)'
    if isnumeric(v), k = find(uk.cluster_id == v);
    else, k = find(uk.unit == v | uk.unit_label == v); if isempty(k), k = find(uk.supertype == v); end, end
    sel = [sel; k(:)]; %#ok<AGROW>
end
uk = uk(unique(sel, 'stable'), :);
if height(uk) > max_units, note = sprintf('; first %d of %d requested cell types', max_units, height(uk)); uk = uk(1:max_units, :); end
end

%% Figures ----------------------------------------------------------------------------------
function f = summary_figure(PW, mode, short, gsel, ctx, show)
% Cohen's kappa (color) and Jaccard index per pair: input pairs x gene sets, or pairs x one column
if mode == "same_gene_set"
    [ip, ~, r] = unique([PW.input_A, PW.input_B], 'rows', 'stable'); [~, c] = ismember(PW.gene_set_A, gsel);
    rows = short(ip(:, 1)) + "  vs  " + short(ip(:, 2)); cols = gsel;
else
    r = (1:height(PW))'; c = ones(height(PW), 1); rows = PW.name_A + "  vs  " + PW.name_B; cols = "all contrasts";
end
nR = numel(rows); nC = numel(cols); [K, J] = deal(nan(nR, nC)); has = false(nR, nC);
idx = sub2ind([nR nC], r, c); K(idx) = PW.kappa; J(idx) = PW.jaccard; has(idx) = true;
[ink, ink2, ~, grid_c] = colors(); mid = [240 239 236] / 255; hi = [0 109 119] / 255;
cmap = mid + linspace(0, 1, 256)' .* (hi - mid);
RGB = ones(nR, nC, 3); kc = round(255 * min(max(K, 0), 1)) + 1;
for i = find(isfinite(K(:)))', [rr, cc] = ind2sub([nR nC], i); RGB(rr, cc, :) = reshape(cmap(kc(i), :), 1, 1, 3); end
ttl = ["Agreement of AS_activity results" + AS_lib.ternary(strlength(ctx) > 0, ": " + ctx, ""), ...
       "k = Cohen's kappa of the UP / DOWN / n.s. calls (tests testable by both)" + ...
       AS_lib.ternary(any(has(:) & isnan(K(:))), "; white: kappa n/a (no test, or one call category only)", ""), ...
       "J = Jaccard index of the significant calls (same call / significant in either)" + ...
       AS_lib.ternary(any(~has(:)), "; - = no pair (the gene set is not in both inputs)", "")];
w = fig_width(max(560, 220 + 95 * nC + 6.5 * max(strlength(rows))), ttl); h = max(300, 210 + 42 * nR);
[f, ax] = new_figure(w, h, show);
image(ax, RGB);
for x = 1.5:1:nC, xline(ax, x, 'Color', grid_c, 'LineWidth', 1); end
for y = 1.5:1:nR, yline(ax, y, 'Color', grid_c, 'LineWidth', 1); end
for i = find(has(:))'
    [rr, cc] = ind2sub([nR nC], i);
    text(ax, cc, rr, sprintf('k %s\nJ %s', num(K(i)), num(J(i))), 'HorizontalAlignment', 'center', 'FontSize', 7.5, ...
         'Color', AS_lib.ternary(luma(RGB(rr, cc, :)) < 0.5, [1 1 1], ink));
end
for i = find(~has(:))', [rr, cc] = ind2sub([nR nC], i); text(ax, cc, rr, "-", 'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', ink2); end
colormap(ax, cmap); clim(ax, [0 1]); cb = colorbar(ax); cb.Color = ink2; cb.Label.String = "Cohen's kappa (values < 0 at 0)"; cb.Label.Color = ink2;
set(ax, 'YDir', 'reverse', 'XTick', 1:nC, 'XTickLabel', cols, 'YTick', 1:nR, 'YTickLabel', rows, 'TickLabelInterpreter', 'none', ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0], 'Box', 'on');
xlim(ax, [0.5 nC + 0.5]); ylim(ax, [0.5 nR + 0.5]); if nC > 1, xtickangle(ax, 35); end
title(ax, ttl(1), 'Interpreter', 'none', 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
subtitle(ax, ttl(2:3), 'Interpreter', 'none', 'FontSize', 7.5, 'Color', ink2);
end

function f = counts_figure(X, items, ctx, show)
% Number of cell types with UP / DOWN calls per item x contrast (NaN, drawn as "-": contrast not in the item)
cons = unique(cell2mat(cellfun(@(Y) Y.contrast_i, X, 'UniformOutput', false)));
D = AS_lib.design(); nI = numel(X); nC = numel(cons); [NU, ND] = deal(nan(nI, nC)); n_test = zeros(nI, 1);
for k = 1:nI
    Y = X{k}; n_test(k) = numel(unique(Y.unit(Y.call ~= "NT")));
    for c = 1:nC
        kk = Y.contrast_i == cons(c);
        if any(kk), NU(k, c) = sum(Y.call(kk) == "UP"); ND(k, c) = sum(Y.call(kk) == "DOWN"); end
    end
end
[ink, ink2] = colors(); mid = [240 239 236] / 255;
rl = items.name + " (" + n_test + ")";
ttl = ["Significant calls per item and contrast" + AS_lib.ternary(strlength(ctx) > 0, ": " + ctx, ""), ...
       "number of cell types with UP / DOWN calls; (n) = cell types testable in any contrast shown" + ...
       AS_lib.ternary(any(isnan(NU(:))), "; - = contrast not in the item", "")];
w = fig_width(max(760, 2 * (110 + 75 * nC) + 6.5 * max(strlength(rl)) + 60), ttl); h = max(360, 240 + 26 * nI);
f = new_figure(w, h, show, false);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');
title(tl, ttl(1), 'Interpreter', 'none', 'FontSize', 9, 'Color', ink); subtitle(tl, ttl(2), 'Interpreter', 'none', 'FontSize', 8, 'Color', ink2);
cols = {[227 73 72] / 255, [42 120 214] / 255}; names = ["UP", "DOWN"]; Ns = {NU, ND};
for s = 1:2
    ax = nexttile(tl); N = Ns{s}; top = max(1, max(N(:)));
    imagesc(ax, N, 'AlphaData', ~isnan(N)); clim(ax, [0 top]); colormap(ax, mid + linspace(0, 1, 256)' .* (cols{s} - mid));
    cb = colorbar(ax); cb.Color = ink2;
    for i = 1:nI
        for c = 1:nC
            text(ax, c, i, AS_lib.ternary(isnan(N(i, c)), "-", string(N(i, c))), 'HorizontalAlignment', 'center', 'FontSize', 8, ...
                 'Color', AS_lib.ternary(N(i, c) / top > 0.6, [1 1 1], ink));
        end
    end
    ylab = rl; if s == 2, ylab(:) = ""; end
    set(ax, 'XTick', 1:nC, 'XTickLabel', D.pair_label(cons), 'YTick', 1:nI, 'YTickLabel', ylab, 'TickLabelInterpreter', 'none', ...
        'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0]);
    xtickangle(ax, 35); title(ax, names(s), 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
end
end

function f = classes_figure(T, B, o, ttl, show)
% Classes of the tests significant in A or B, per contrast
[CN, CL] = class_palette(); sc = CN(1:7); nC = height(B); Y = zeros(nC, 7);
for c = 1:nC, for s = 1:7, Y(c, s) = sum(T.contrast_i == B.contrast_i(c) & T.class == sc(s)); end, end
[ink, ink2] = colors();
sub = sprintf(['bars: tests significant in A or B (both n.s. and not testable left out); k = Cohen''s kappa; a/b = same significant ' ...
               'call / significant in either. All contrasts: agreement %s, kappa %s, %d testable by both'], pct(o.agreement), num(o.kappa), o.n_both_testable);
f = new_figure(fig_width(max(640, 160 + 80 * nC), [ttl, sub]), 600, show, false);
tl = tiledlayout(f, 1, 1, 'Padding', 'compact'); ax = nexttile(tl);
x = 1:nC; Yb = Y; if nC == 1, x = [1 2]; Yb = [Y; nan(1, 7)]; end   % one bar: keep the stacking
hb = bar(ax, x, Yb, 'stacked', 'EdgeColor', 'none', 'BarWidth', 0.7);
for s = 1:7, hb(s).FaceColor = CL(s, :); end
top = max([sum(Y, 2); 1]);
for c = 1:nC
    text(ax, c, sum(Y(c, :)) + 0.02 * top, sprintf('k=%s\n%d/%d', num(B.kappa(c)), B.n_same_sig(c), B.n_any_sig(c)), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7, 'Color', ink2);
end
xlim(ax, [0.5 nC + 0.5]); ylim(ax, [0, top * 1.25]);
set(ax, 'XTick', 1:nC, 'XTickLabel', B.contrast, 'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLabelInterpreter', 'none', 'Box', 'off');
xtickangle(ax, 35); ylabel(ax, sprintf('%ss significant in A or B', o.level), 'Color', ink2);
lg = legend(hb, sc, 'Orientation', 'horizontal', 'NumColumns', 4, 'FontSize', 8, 'TextColor', ink2, 'Box', 'off'); lg.Layout.Tile = 'south';
title(tl, ttl, 'FontSize', 9, 'Color', ink, 'Interpreter', 'none'); subtitle(tl, sub, 'FontSize', 7.5, 'Color', ink2, 'Interpreter', 'none');
end

function f = effects_figure(T, o, eff, ttl, show)
% Effect of A vs effect of B over the tests testable by both, colored by class (robust axes)
[CN, CL] = class_palette(); [ink, ink2, ~, grid_c] = colors();
k = ~startsWith(T.class, "NT") & isfinite(T.effect_A) & isfinite(T.effect_B);
xr = robust_lim(T.effect_A(k)); yr = robust_lim(T.effect_B(k));
ex = min(max(T.effect_A, xr(1)), xr(2)); ey = min(max(T.effect_B, yr(1)), yr(2));
clip = k & (ex ~= T.effect_A | ey ~= T.effect_B);
sub = sprintf('Spearman rho %s (n = %d)%s', num(o.rho), sum(k), AS_lib.ternary(any(clip), sprintf('; %d points beyond the axes drawn at the edge (stars)', sum(clip)), ''));
f = new_figure(fig_width(640, [ttl, sub]), 560, show, false);
tl = tiledlayout(f, 1, 1, 'Padding', 'compact'); ax = nexttile(tl); hold(ax, 'on');
present = intersect(CN([8, 1:7]), unique(T.class(k)), 'stable'); hl = gobjects(0);
for cls = present(:)'
    kk = k & T.class == cls; ns = cls == "both n.s."; col = CL(CN == cls, :);
    scatter(ax, ex(kk & ~clip), ey(kk & ~clip), AS_lib.ternary(ns, 6, 14), col, 'filled', 'MarkerFaceAlpha', AS_lib.ternary(ns, 0.35, 0.85), 'HandleVisibility', 'off');
    scatter(ax, ex(kk & clip), ey(kk & clip), AS_lib.ternary(ns, 24, 60), col, 'p', 'filled', 'MarkerEdgeColor', ink, 'LineWidth', 0.3, 'HandleVisibility', 'off');   % beyond the axes
    hl(end + 1) = scatter(ax, NaN, NaN, 14, col, 'filled', 'DisplayName', cls); %#ok<AGROW>
end
xlim(ax, xr); ylim(ax, yr);
xline(ax, 0, 'Color', grid_c, 'HandleVisibility', 'off'); yline(ax, 0, 'Color', grid_c, 'HandleVisibility', 'off');
xlabel(ax, "A: " + eff(1), 'Color', ink2, 'Interpreter', 'none'); ylabel(ax, "B: " + eff(2), 'Color', ink2, 'Interpreter', 'none');
set(ax, 'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'Box', 'off');
if ~isempty(hl), lg = legend(hl, 'FontSize', 7, 'TextColor', ink2, 'Box', 'off', 'Interpreter', 'none'); lg.Layout.Tile = 'east'; end
title(tl, ttl, 'FontSize', 9, 'Color', ink, 'Interpreter', 'none'); subtitle(tl, sub, 'FontSize', 7.5, 'Color', ink2, 'Interpreter', 'none');
end

function f = map_figure(T, uk, ttl, show)
% Class of every cell type x contrast, with short codes
[CN, CL] = class_palette(); [ink, ink2, bg] = colors();
code = ["both+", "A+", "B+", "both-", "A-", "B-", "opp", "", "nt A", "nt B", "nt"];
[cons, ia] = unique(T.contrast_i); clab = T.contrast(ia); nU = height(uk); nC = numel(cons);
K = repmat("NT both", nU, nC);
[~, iu] = ismember(T.unit, uk.unit); [~, ic] = ismember(T.contrast_i, cons);
kk = iu > 0 & ic > 0; K(sub2ind([nU nC], iu(kk), ic(kk))) = T.class(kk);
[~, ci] = ismember(K, CN); RGB = reshape(CL(ci(:), :), nU, nC, 3);
rl = uk.unit_label; rl(ismissing(rl)) = uk.unit(ismissing(rl));
sub = "A+ / A- = significant in A only, B+ / B- = in B only, both = same call in both, opp = opposite directions; nt = not testable (A, B or both)";
w = fig_width(max(760, 300 + 95 * nC + 7 * max(strlength(rl))), [ttl, sub]); h = max(400, 230 + 22 * nU);
[f, ax] = new_figure(w, h, show);
image(ax, RGB);
for x = 1.5:1:nC, xline(ax, x, 'Color', bg, 'LineWidth', 1); end
for y = 1.5:1:nU, yline(ax, y, 'Color', bg, 'LineWidth', 1); end
for r = 1:nU
    for c = 1:nC
        t = code(ci(r, c)); if strlength(t) == 0, continue; end
        text(ax, c, r, t, 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', AS_lib.ternary(luma(CL(ci(r, c), :)) < 0.5, [1 1 1], ink));
    end
end
set(ax, 'YDir', 'reverse', 'XTick', 1:nC, 'XTickLabel', clab, 'YTick', 1:nU, 'YTickLabel', rl, 'TickLabelInterpreter', 'none', ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0], 'Box', 'on');
xlim(ax, [0.5 nC + 0.5]); ylim(ax, [0.5 nU + 0.5]); xtickangle(ax, 35);
hh = gobjects(0);
for i = find(ismember(CN, K(:)))
    hh(end + 1) = patch(ax, NaN, NaN, CL(i, :), 'EdgeColor', ink2, 'DisplayName', CN(i) + AS_lib.ternary(strlength(code(i)) > 0, " (" + code(i) + ")", "")); %#ok<AGROW>
end
legend(ax, hh, 'Location', 'eastoutside', 'FontSize', 7, 'TextColor', ink2, 'Box', 'off', 'Interpreter', 'none');
title(ax, ttl, 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink, 'Interpreter', 'none');
subtitle(ax, sub, 'FontSize', 7.5, 'Color', ink2, 'Interpreter', 'none');
end

function [names, cols] = class_palette()
names = ["both UP", "A only UP", "B only UP", "both DOWN", "A only DOWN", "B only DOWN", "opposite", "both n.s.", "NT A", "NT B", "NT both"];
cols = [200 52 52; 246 179 170; 235 104 52; 32 96 186; 183 211 246; 42 170 170; 11 11 11; 195 194 183; ...
        226 218 236; 216 232 214; 255 255 255] / 255;
end

function [ink, ink2, bg, grid_c] = colors()
ink = [11 11 11] / 255; ink2 = [82 81 78] / 255; bg = [252 252 251] / 255; grid_c = [225 224 217] / 255;
end

function [fig, ax] = new_figure(w, h, show, with_axes)
if nargin < 4, with_axes = true; end
if show, scr = get(groot, 'ScreenSize'); w = min(w, scr(3) - 60); h = min(h, scr(4) - 120); end
fig = figure('Color', [252 252 251] / 255, 'Position', [60 60 w h], 'Visible', AS_lib.ternary(show, 'on', 'off'));
ax = []; if with_axes, ax = axes(fig); hold(ax, 'on'); end
end

function lim = robust_lim(x)
% Axis limits from the 0.5-99.5th percentiles (all of the data when small), including 0, with a margin
x = x(isfinite(x));
if isempty(x), lim = [-1 1]; return; end
if numel(x) >= 200, lo = prctile(x, 0.5); hi = prctile(x, 99.5); else, lo = min(x); hi = max(x); end
lo = min(lo, 0); hi = max(hi, 0); pad = 0.05 * max(hi - lo, eps); lim = [lo - pad, hi + pad];
end

function v = luma(c)
c = c(:)'; v = 0.2126 * c(1) + 0.7152 * c(2) + 0.0722 * c(3);
end

function w = fig_width(w, lines)
w = max(w, 120 + 6.2 * max(strlength(string(lines))));
end

function t = pct(x)
if isnan(x), t = "n/a"; else, t = sprintf('%.1f%%', 100 * x); end
end

function t = num(x)
if isnan(x), t = "n/a"; else, t = sprintf('%.2f', x); end
end

function M = rmrows(M)
M.Properties.RowNames = {};
end

function save_fig(f, base)
exportgraphics(f, base + ".png", 'Resolution', 200);
exportgraphics(f, base + ".pdf", 'ContentType', 'vector');
end
