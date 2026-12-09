function fig = AS_activity_plot(R, opt)
% Dot plot, heatmap or count overview of AS_activity results (see README.md).
%
%   AS_activity_plot(R)                                                 dot plot per gene set, auto cell types
%   AS_activity_plot(folder, 'type', "heatmap", 'gene_set', "rPRG_T_rPRG_H", 'units', [1638 2299 2375])
%   AS_activity_plot(R, 'type', "counts", 'file', "overview")           saves overview.png / .pdf
%
% R     table from AS_activity, or a result folder / its all_results.csv (settings from settings.json)
% Options
%   type ("dotplot" | "heatmap" | "counts"), gene_set ("" = one figure per gene set), units ([] = cell types
%   with significant calls; cluster ids, cluster labels, supertype labels), contrasts ([] = all), max_units (80),
%   clim, max_q_log (10), label ("label" | "id"), show_values (true), file ("" = no files; else
%   <file>_<gene_set>.png/.pdf, counts <file>.png/.pdf; a "*" in file stands for the gene set),
%   show ([] = only when not saving), title
% fig   figure handles (Tag = gene set, or "counts")

arguments
    R
    opt.type (1, 1) string {mustBeMember(opt.type, ["dotplot", "heatmap", "counts"])} = "dotplot"
    opt.gene_set (1, 1) string = ""
    opt.units = []
    opt.contrasts = []
    opt.max_units (1, 1) double {mustBePositive, mustBeInteger} = 80
    opt.clim (1, :) double {mustBeFinite, mustBePositive} = []
    opt.max_q_log (1, 1) double {mustBePositive} = 10
    opt.label (1, 1) string {mustBeMember(opt.label, ["label", "id"])} = "label"
    opt.show_values (1, 1) logical = true
    opt.file (1, 1) string = ""
    opt.show {mustBeScalarOrEmpty, mustBeNumericOrLogical} = []
    opt.title (1, 1) string = ""
end

%% Results and settings
[R, S] = load_results(R);
if strlength(opt.gene_set) > 0
    if ~any(R.gene_set == opt.gene_set), error('Gene set %s is not in R (%s)', opt.gene_set, strjoin(unique(R.gene_set, 'stable')', ', ')); end
    R = R(R.gene_set == opt.gene_set, :);
end
[~, ia] = unique(R.contrast_i); cons = sortrows(R(ia, {'contrast_i', 'contrast'}), 'contrast_i');
if ~isempty(opt.contrasts)
    j = AS_lib.parse_contrasts(opt.contrasts, AS_lib.design());
    [tf, k] = ismember(j, cons.contrast_i);
    if any(~tf), warning('Contrasts not in R are skipped: %s', strjoin(string(j(~tf)), ', ')); end
    if ~any(tf), error('None of the requested contrasts are in R. Available: %s', strjoin(cons.contrast', '; ')); end
    cons = cons(k(tf), :);
end
R = R(ismember(R.contrast_i, cons.contrast_i), :);
show = opt.show; if isempty(show), show = strlength(opt.file) == 0; end

%% Figures
if opt.type == "counts"
    fig = counts_figure(R, S, cons, opt, show); fig.Tag = "counts";
    if strlength(opt.file) > 0, save_fig(fig, file_base(opt.file, "")); end
else
    fig = gobjects(0);
    for g = unique(R.gene_set, 'stable')'
        f = unit_figure(R(R.gene_set == g, :), S, cons, opt, show);
        if isempty(f), continue; end
        f.Tag = g; fig(end + 1) = f; %#ok<AGROW>
        if strlength(opt.file) > 0, save_fig(f, file_base(opt.file, g)); end
    end
    if isempty(fig), warning('No figure drawn'); end
end
if ~show && nargout == 0 && strlength(opt.file) > 0, close(fig); end
end

%% ------------------------------------------------------------------------------------------
function [R, S] = load_results(R)
% AS_activity table, or all_results.csv (or its folder) with settings.json next to it
if ~istable(R)
    f = string(R); if isfolder(f), f = fullfile(f, "all_results.csv"); end
    if ~isfile(f), error('Not found: %s', f); end
    o = detectImportOptions(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    o = setvartype(o, cellstr(intersect(["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], string(o.VariableNames))), 'string');
    js = fullfile(fileparts(f), "settings.json");
    if ~isfile(js), error('No settings.json next to %s', f); end
    S = jsondecode(fileread(js)); R = readtable(f, o);
else
    S = R.Properties.UserData;
end
if ~isstruct(S) || ~isfield(S, 'mode'), error('R has no AS_activity settings (R.Properties.UserData, or settings.json)'); end
for v = ["AS_name", "mode", "level", "effect_type", "stat", "stat_desc", "rule", "label"], S.(v) = string(S.(v)); end
S.subsample.rule = string(S.subsample.rule); S.subsample.label = string(S.subsample.label);
for v = ["gene_set", "unit", "unit_label", "supertype", "contrast", "call"], R.(v) = string(R.(v)); end
R.significant = logical(R.significant);
end

function fig = unit_figure(R, S, cons, opt, show)
% Cell types x contrasts of one gene set (heatmap or dot plot); [] when nothing to show
use_p = S.stat == "p"; alpha = S.alpha; cutoff = S.effect_cutoff; eff_type = S.effect_type; g = R.gene_set(1); fig = [];

% Cell types (rows), in the order given
[~, ia] = unique(R.unit, 'stable'); ukeys = R(ia, {'unit', 'cluster_id', 'unit_label', 'supertype'});
units = opt.units; if ischar(units) || iscellstr(units), units = string(units); end
if isempty(units)
    qcol = AS_lib.ternary(use_p, 'p', 'q');
    n_sig = groupsummary(R(R.significant, {'unit', qcol}), 'unit', 'min', qcol);
    if height(n_sig) == 0, warning('%s: no significant calls in the chosen contrasts; no figure', g); return; end
    n_sig = sortrows(n_sig, {'GroupCount', ['min_' qcol]}, {'descend', 'ascend'});
    if height(n_sig) > opt.max_units
        fprintf('%s: %d cell types have significant calls; showing the %d with the most (max_units)\n', g, height(n_sig), opt.max_units);
        n_sig = n_sig(1:opt.max_units, :);
    end
    ukeys = ukeys(ismember(ukeys.unit, n_sig.unit), :);
    if all(~isnan(ukeys.cluster_id)), ukeys = sortrows(ukeys, 'cluster_id'); end
else
    if isnumeric(units) && S.level == "supertype", error('At supertype level give supertype labels as units'); end
    pick = [];
    for v = units(:)'
        if isnumeric(v), k = find(ukeys.cluster_id == v);
        else
            k = find(ukeys.unit == v | ukeys.unit_label == v);
            if isempty(k), k = find(ukeys.supertype == v); end   % a supertype: its clusters
        end
        if isempty(k), warning('%s: %s is not in the results', g, string(v)); end
        pick = [pick; k(:)]; %#ok<AGROW>
    end
    pick = unique(pick, 'stable');
    if isempty(pick), error('None of the requested cell types are in the results'); end
    ukeys = ukeys(pick, :);
    if height(ukeys) > opt.max_units
        warning('%d cell types; showing the first %d (raise max_units)', height(ukeys), opt.max_units);
        ukeys = ukeys(1:opt.max_units, :);
    end
end

% Matrices: rows = cell types, columns = contrasts
nU = height(ukeys); nC = height(cons);
[E, Q] = deal(nan(nU, nC)); C = repmat("NT", nU, nC);
[~, iu] = ismember(R.unit, ukeys.unit); [~, ic] = ismember(R.contrast_i, cons.contrast_i);
k = iu > 0 & ic > 0; idx = sub2ind([nU, nC], iu(k), ic(k));
E(idx) = R.effect(k); C(idx) = R.call(k);
if use_p, Q(idx) = R.p(k); else, Q(idx) = R.q(k); end
sig = C == "UP" | C == "DOWN";
if ~any(sig(:)), warning('%s: no significant tests among the cell types and contrasts shown', g); end

% Color scale: |effect| from the cutoff to m on 25-100% of each half; infinite / missing effects of
% significant calls take the end color
fin = sig & isfinite(E);
if ~isempty(opt.clim), m = max(abs(opt.clim));
elseif any(fin(:)), m = max(2 * cutoff, prctile(abs(E(fin)), 95));
else, m = max(2 * cutoff, 1); end
if m <= cutoff, m = 1.5 * max(cutoff, eps); end
Ed = E;
Ed(sig & (isnan(E) | E == Inf) & C == "UP") = m; Ed(sig & (isnan(E) | E == -Inf) & C == "DOWN") = -m;
Ed = min(max(Ed, -m), m);
clipped = any(abs(E(sig)) > m);
cmap = cutoff_map(256, m, cutoff);

if opt.label == "id", rlab = ukeys.unit; else, rlab = ukeys.unit_label; end
rlab(ismissing(rlab)) = ukeys.unit(ismissing(rlab));
ttl = opt.title;
if strlength(ttl) == 0
    ttl = sprintf('%s, %s, %s (%s); significant = %s', g, S.AS_name, replace(S.mode, ["_", "ttest"], [" ", "t-test"]), S.level, S.rule);
    if isfield(S, 'roi_d') && ~isempty(S.roi_d), ttl = string(ttl) + "; cells of " + S.AP; end
end
if S.subsample.rule ~= "none", ttl = string(ttl) + "; subsampled: " + S.subsample.label + " (call = majority of the draws)"; end
if opt.type == "heatmap"
    line2 = sprintf('color = %s of significant tests (UP red, DOWN blue); grey = n.s.; white "nt" = not testable', eff_type);
else
    line2 = sprintf('significant tests only: color = %s (UP red, DOWN blue), size = -log10 %s', eff_type, AS_lib.ternary(use_p, 'p', 'FDR'));
end
line3 = AS_lib.ternary(use_p, "p: ", "q: ") + S.stat_desc;
if any(isinf(E(sig))), line3 = line3 + "; Inf = control SD 0"; end

% Figure
nchar = max(strlength([string(ttl), string(line2), line3]));
w = max([560, 170 + 95 * nC + 7 * max(strlength(rlab)), 120 + 6.4 * nchar / AS_lib.ternary(opt.type == "dotplot", 0.72, 0.85)]);
h = max(380, 200 + 24 * nU);
[fig, ax] = new_figure(w, h, show);
grey_ns = [195 194 183] / 255; ink = [11 11 11] / 255; ink2 = [82 81 78] / 255; grid_c = [225 224 217] / 255;
if opt.type == "heatmap"
    RGB = ones(nU, nC, 3);                                    % white = not testable
    for r = 1:nU
        for c = 1:nC
            if C(r, c) == "NS", RGB(r, c, :) = reshape(grey_ns, 1, 1, 3);
            elseif sig(r, c), RGB(r, c, :) = reshape(cmap(color_index(Ed(r, c), m, size(cmap, 1)), :), 1, 1, 3); end
        end
    end
    image(ax, RGB);
    for c = 1.5:1:nC, xline(ax, c, 'Color', grid_c, 'LineWidth', 1); end
    for r = 1.5:1:nU, yline(ax, r, 'Color', grid_c, 'LineWidth', 1); end
else
    for c = 1:nC, xline(ax, c, 'Color', grid_c, 'LineWidth', 0.5, 'Layer', 'bottom'); end
    for r = 1:nU, yline(ax, r, 'Color', grid_c, 'LineWidth', 0.5, 'Layer', 'bottom'); end
end
colormap(ax, cmap); clim(ax, [-m m]);
cb = colorbar(ax); cb.Color = ink2; cb.Label.Color = ink2;
cb.Label.String = eff_type + " (test vs control)" + AS_lib.ternary(clipped, sprintf(", saturated beyond +/-%.2g", m), "");
set(ax, 'YDir', 'reverse', 'XTick', 1:nC, 'XTickLabel', cons.contrast, 'YTick', 1:nU, 'YTickLabel', rlab, 'TickLabelInterpreter', 'none', ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0], 'Box', 'on');
xlim(ax, [0.5, nC + 0.5]); ylim(ax, [0.5, nU + 0.5]); xtickangle(ax, 35);
title(ax, {ttl, line2, line3}, 'Interpreter', 'none', 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
if opt.type == "dotplot"                                      % room for the dot-size legend
    set(ax, 'Units', 'points'); ax.Position(3) = ax.Position(3) - 95; set(ax, 'Units', 'normalized');
end
drawnow;
set(ax, 'Units', 'points'); ap = ax.Position; set(ax, 'Units', 'normalized');   % row / column pitch in points
pitch = min(ap(4) / nU, ap(3) / nC);
if ap(4) / nU < 10, set(ax, 'FontSize', max(5, floor(0.8 * ap(4) / nU))); end
if opt.type == "heatmap"
    fs = min(7, max(4, floor(0.55 * min(ap(4) / nU, ap(3) / nC / 3))));
    for r = 1:nU
        for c = 1:nC
            if sig(r, c) && opt.show_values
                bg = squeeze(RGB(r, c, :))';
                tc = AS_lib.ternary(0.2126 * bg(1) + 0.7152 * bg(2) + 0.0722 * bg(3) < 0.5, [1 1 1], ink);
                text(ax, c, r, value_text(E(r, c)), 'HorizontalAlignment', 'center', 'FontSize', fs, 'Color', tc);
            elseif C(r, c) == "NT"
                text(ax, c, r, 'nt', 'HorizontalAlignment', 'center', 'FontSize', max(4, fs - 1), 'Color', ink2);
            end
        end
    end
    return
end
v0 = -log10(alpha); vmax = opt.max_q_log;
if vmax <= v0, error('max_q_log must exceed -log10(%g) = %.2f', alpha, v0); end
smax = min(260, (0.9 * pitch) ^ 2); smin = max(4, 0.08 * smax);   % marker area (points^2)
[rr, cc] = find(sig);
if ~isempty(rr)
    scatter(ax, cc, rr, dot_size(-log10(max(Q(sig), realmin)), v0, vmax, smin, smax), Ed(sig), 'filled', ...
            'MarkerEdgeColor', ink2, 'LineWidth', 0.4);
end
% size legend: fixed size in points, top-aligned with the plot, right of the colorbar
set(cb, 'Units', 'points'); cp = cb.Position; set(cb, 'Units', 'normalized');
lv = unique([v0, 2, 3, 5, vmax]); lv = lv(lv >= v0 & lv <= vmax);
rmax = sqrt(smax) / 2; step = max(16, 2 * rmax + 4); lh = (numel(lv) + 1) * step; lw = 2 * rmax + 70;
lg = axes(fig, 'Units', 'points', 'Position', [cp(1) + cp(3) + 40, ap(2) + ap(4) - lh, lw, lh], 'Visible', 'off');
hold(lg, 'on'); xlim(lg, [0 lw]); ylim(lg, [0 lh]);
text(lg, 0, lh - step / 2, 'dot size', 'FontSize', 8, 'Color', ink2);
for i = 1:numel(lv)
    y = lh - (i + 0.5) * step;
    scatter(lg, rmax, y, dot_size(lv(i), v0, vmax, smin, smax), [0.6 0.6 0.6], 'filled', 'MarkerEdgeColor', ink2);
    text(lg, 2 * rmax + 6, y, sprintf('%s %s', AS_lib.ternary(use_p, 'p', 'q'), q_text(lv(i), vmax)), 'FontSize', 7, 'Color', ink2);
end
set(lg, 'Units', 'normalized');
end

function fig = counts_figure(R, S, cons, opt, show)
% Number of cell types with UP and DOWN calls per gene set x contrast
gsets = unique(R.gene_set, 'stable'); nG = numel(gsets); nC = height(cons);
[NU, ND] = deal(zeros(nG, nC)); n_test = zeros(nG, 1);
for i = 1:nG
    Ri = R(R.gene_set == gsets(i), :); n_test(i) = numel(unique(Ri.unit(Ri.call ~= "NT")));
    for c = 1:nC
        k = Ri.contrast_i == cons.contrast_i(c);
        NU(i, c) = sum(Ri.call(k) == "UP"); ND(i, c) = sum(Ri.call(k) == "DOWN");
    end
end
ink = [11 11 11] / 255; ink2 = [82 81 78] / 255; mid = [240 239 236] / 255;
ttl = opt.title; if strlength(ttl) == 0, ttl = S.label; end
sub = ["number of " + S.level + "s with significant calls (" + S.rule + ")", "(n) = " + S.level + "s testable in any contrast shown"];
w = max([760, 2 * (110 + 75 * nC) + 8 * max(strlength(gsets)) + 60, 7 * strlength(ttl) + 80]); h = max(360, 240 + 26 * nG);
fig = new_figure(w, h, show, false);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
title(tl, [string(ttl), sub], 'Interpreter', 'none', 'FontSize', 9, 'Color', ink);
cols = {[227 73 72] / 255, [42 120 214] / 255}; names = ["UP", "DOWN"]; Ns = {NU, ND};
for s = 1:2
    ax = nexttile(tl); N = Ns{s}; top = max(1, max(N(:)));
    imagesc(ax, N); clim(ax, [0 top]); colormap(ax, mid + linspace(0, 1, 256)' .* (cols{s} - mid));
    cb = colorbar(ax); cb.Color = ink2;
    for i = 1:nG
        for c = 1:nC
            text(ax, c, i, string(N(i, c)), 'HorizontalAlignment', 'center', 'FontSize', 8, ...
                 'Color', AS_lib.ternary(N(i, c) / top > 0.6, [1 1 1], ink));
        end
    end
    ylab = gsets + " (" + n_test + ")"; if s == 2, ylab(:) = ""; end
    set(ax, 'XTick', 1:nC, 'XTickLabel', cons.contrast, 'YTick', 1:nG, 'YTickLabel', ylab, 'TickLabelInterpreter', 'none', ...
        'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'TickLength', [0 0]);
    xtickangle(ax, 35);
    title(ax, names(s), 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
end
end

function [fig, ax] = new_figure(w, h, show, with_axes)
if nargin < 4, with_axes = true; end
if show, scr = get(groot, 'ScreenSize'); w = min(w, scr(3) - 60); h = min(h, scr(4) - 120); end
fig = figure('Color', [252 252 251] / 255, 'Position', [60 60 w h], 'Visible', AS_lib.ternary(show, 'on', 'off'));
ax = [];
if with_axes, ax = axes(fig); hold(ax, 'on'); end
end

function base = file_base(file, g)
% <file>_<gene set>, or the gene set in place of a "*" in file (g = "" for the count overview)
[d, n, e] = fileparts(file);
if ismember(lower(e), [".png", ".pdf"]), base = fullfile(d, n); else, base = file; end
if contains(base, "*"), base = replace(base, "*", AS_lib.ternary(strlength(g) > 0, g, "counts"));
elseif strlength(g) > 0, base = base + "_" + g; end
end

function save_fig(fig, base)
if ~isfolder(fileparts(base)) && strlength(fileparts(base)) > 0, mkdir(fileparts(base)); end
exportgraphics(fig, base + ".png", 'Resolution', 200);
exportgraphics(fig, base + ".pdf", 'ContentType', 'vector');
fprintf('Saved %s.png / .pdf\n', base);
end

function k = color_index(v, m, n)
k = round((v + m) / (2 * m) * (n - 1)) + 1; k = min(max(k, 1), n);
end

function c = cutoff_map(n, m, cut)
% Diverging map over [-m, m]: neutral inside the cutoff; beyond it 25-100% of blue (below) / red (above)
lo = [42 120 214] / 255; mid = [240 239 236] / 255; hi = [227 73 72] / 255;
v = linspace(-m, m, n)'; c = repmat(mid, n, 1);
t = 0.25 + 0.75 * min(1, max(0, (abs(v) - cut) / max(m - cut, eps)));
up = v >= cut & v > 0; dn = v <= -cut & v < 0;
c(up, :) = mid + t(up) .* (hi - mid); c(dn, :) = mid + t(dn) .* (lo - mid);
end

function s = dot_size(v, v0, vmax, smin, smax)
% marker area: smin at the significance threshold, smax at vmax
s = smin + (smax - smin) * (min(v, vmax) - v0) / max(vmax - v0, eps);
end

function t = q_text(v, vmax)
if v >= vmax, t = sprintf('<= 1e-%g', vmax); return; end
q = 10 ^ -v;
if q >= 0.01, t = sprintf('= %.2g', q); else, t = sprintf('= %.0e', q); end
end

function t = value_text(e)
if isnan(e), t = 'n/a'; elseif isinf(e), t = AS_lib.ternary(e > 0, '+Inf', '-Inf'); else, t = sprintf('%.2f', e); end
end
