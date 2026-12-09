% HY_EA_Rev_ED_Fig_19.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% Replaced by Matlab/final_revision/HY_EA_Rev_Fig_S19_v1_short.m. This version used the July
% DEG results (Libra) and the fdr_bh-based activity-score results.
% Extended Data Fig. 16c-d: Fos DE in behavior MERFISH (Wilcoxon rank-sum test) compared with the snRNA-seq DEGs (edgeR); heatmaps (16c) and counts of responsive supertypes (16d).
% It takes the snRNA-seq DEG results from HY_EA_Rev_ED_Fig_17.m (July DE tables); see superseded/README.md.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

%%
GOI = 'Fos';
scVI_ver = 'AIT21_Mfish';

cl_res = 'supertype';
cl_label = st_id_label;

data_type = 'rf_filtered';

tmp = readtable(['path/to/' scVI_ver '.MERFISH_' cl_res '_' data_type '.csv'],'ReadVariableNames',1);
cluster_label = tmp.x; 

ind_beh_pair = [1 1 2;2 3 3]; 
Beh_label = cell(1,size(ind_beh_pair,2));
for i=1:size(ind_beh_pair,2)
    Beh_label{i} = [Behavior_disp{ind_beh_pair(2,i)} ' vs ' Behavior_disp{ind_beh_pair(1,i)}];
end

%% DE - wilcox
thr_p_adj = 0.01; thr_log2FC = log2(2); 
test_use = 'wilcox';

fpath_DE = ['path/to/' scVI_ver '.MERFISH_' cl_res '_' test_use '_' data_type '_sub']; 

num.IEG_UP = zeros(size(ind_beh_pair,2),length(cluster_label));
num.IEG_DOWN = zeros(size(ind_beh_pair,2),length(cluster_label));

info.rPRG_UP = cell(size(ind_beh_pair,2),length(cluster_label));
info.rPRG_DOWN = cell(size(ind_beh_pair,2),length(cluster_label));
info.dPRG_UP = cell(size(ind_beh_pair,2),length(cluster_label));
info.dPRG_DOWN = cell(size(ind_beh_pair,2),length(cluster_label));

avg_logFC = NaN(length(cluster_label),size(ind_beh_pair,2));
p_val_adj = NaN(length(cluster_label),size(ind_beh_pair,2));

num_DEGs_UP = zeros(length(cluster_label),size(ind_beh_pair,2));
num_DEGs_DOWN = zeros(length(cluster_label),size(ind_beh_pair,2));

IEGs_UP = cell(size(ind_beh_pair,2),1); IEGs_DOWN = cell(size(ind_beh_pair,2),1);
IEGs_r_UP = cell(size(ind_beh_pair,2),1); IEGs_r_DOWN = cell(size(ind_beh_pair,2),1);
num_IEGs_UP = zeros(length(cluster_label),size(ind_beh_pair,2));
num_IEGs_DOWN = zeros(length(cluster_label),size(ind_beh_pair,2));
num_IEGs_r_UP = zeros(length(cluster_label),size(ind_beh_pair,2));
num_IEGs_r_DOWN = zeros(length(cluster_label),size(ind_beh_pair,2));

for m=1:size(ind_beh_pair,2)
    IEGs_UP{m,1} = cell(length(cluster_label),1); IEGs_DOWN{m,1} = cell(length(cluster_label),1);
    IEGs_UP{m,2} = nan(length(cluster_label),length(IEGs)); IEGs_UP{m,3} = nan(length(cluster_label),length(IEGs));
    IEGs_DOWN{m,2} = nan(length(cluster_label),length(IEGs)); IEGs_DOWN{m,3} = nan(length(cluster_label),length(IEGs));
    IEGs_r_UP(m,1:3) = IEGs_UP(m,1:3); IEGs_r_DOWN(m,1:3) = IEGs_DOWN(m,1:3);
    for k=1:length(cluster_label)
        fname = [fpath_DE '/' cluster_label{k} '_' num2str(ind_beh_pair(1,m)) '_' num2str(ind_beh_pair(2,m)) '.csv'];
        fid = fopen(fname);
        if fid ~= -1
            DE_result = readtable(fname,'ReadVariableNames',1);
            DE_result.Properties.VariableNames{1} = 'genes';
            [ia,ib] = ismember(DE_result.genes,IEGs);
            ind_IEGs = find(ia); ind_IEGs_ref = ib(ia);
            [ia,ib] = ismember(DE_result.genes,IEGs_r);
            ind_IEGs_r = find(ia); ind_IEGs_r_ref = ib(ia);
    
            ind_p_val = find(DE_result.p_val_adj < thr_p_adj);
            ind_FC_UP = find(DE_result.avg_log2FC > thr_log2FC);
            ind_FC_DOWN = find(DE_result.avg_log2FC < -thr_log2FC);
            ind_UP = intersect(ind_p_val,ind_FC_UP);
            ind_DOWN = intersect(ind_p_val,ind_FC_DOWN);
            num_DEGs_UP(k,m) = length(ind_UP); num_DEGs_DOWN(k,m) = length(ind_DOWN);
            DE_UP = DE_result(ind_UP,:); DE_DOWN = DE_result(ind_DOWN,:);
    
            if ~isempty(ind_UP)
                [ia,ib] = ismember(DE_UP.genes,IEGs);
                ind_IEGs = find(ia); ind_IEGs_ref = ib(ia);
                num_IEGs_UP(k,m) = length(ind_IEGs);
                if ~isempty(ind_IEGs)
                    IEGs_UP{m,1}{k} = DE_UP.genes(ind_IEGs);
                    IEGs_UP{m,2}(k,ind_IEGs_ref) = DE_UP.avg_log2FC(ind_IEGs);
                    IEGs_UP{m,3}(k,ind_IEGs_ref) = DE_UP.p_val_adj(ind_IEGs);
                end
    
                [ia,ib] = ismember(DE_UP.genes,IEGs_r_sorted);
                ind_IEGs_r = find(ia); ind_IEGs_r_ref = ib(ia);
                num_IEGs_r_UP(k,m) = length(ind_IEGs_r);   
                if ~isempty(ind_IEGs_r)
                    IEGs_r_UP{m,1}{k} = DE_UP.genes(ind_IEGs_r);
                    IEGs_r_UP{m,2}(k,ind_IEGs_r_ref) = DE_UP.avg_log2FC(ind_IEGs_r);
                    IEGs_r_UP{m,3}(k,ind_IEGs_r_ref) = DE_UP.p_val_adj(ind_IEGs_r);
                end
            end
    
            if ~isempty(ind_DOWN)
                [ia,ib] = ismember(DE_DOWN.genes,IEGs);
                ind_IEGs = find(ia); ind_IEGs_ref = ib(ia);
                num_IEGs_DOWN(k,m) = length(ind_IEGs);
                if ~isempty(ind_IEGs)
                    IEGs_DOWN{m,1}{k} = DE_DOWN.genes(ind_IEGs);
                    IEGs_DOWN{m,2}(k,ind_IEGs_ref) = DE_DOWN.avg_log2FC(ind_IEGs);
                    IEGs_DOWN{m,3}(k,ind_IEGs_ref) = DE_DOWN.p_val_adj(ind_IEGs);
                end
    
                [ia,ib] = ismember(DE_DOWN.genes,IEGs_r_sorted);
                ind_IEGs_r = find(ia); ind_IEGs_r_ref = ib(ia);
                num_IEGs_r_DOWN(k,m) = length(ind_IEGs_r);   
                if ~isempty(ind_IEGs_r)
                    IEGs_r_DOWN{m,1}{k} = DE_DOWN.genes(ind_IEGs_r);
                    IEGs_r_DOWN{m,2}(k,ind_IEGs_r_ref) = DE_DOWN.avg_log2FC(ind_IEGs_r);
                    IEGs_r_DOWN{m,3}(k,ind_IEGs_r_ref) = DE_DOWN.p_val_adj(ind_IEGs_r);
                end
            end
        end
    end
end

num_IEGs_DOWN = -num_IEGs_DOWN; num_IEGs_r_DOWN = -num_IEGs_r_DOWN;    

%% Comparisons (w/ edgeR)
clear info_GOI*;
load(['path/to/' 'Stat_' cl_res '.mat']);
[~,ind_GOI] = ismember(GOI,IEGs); 
for k=1:size(ind_beh_pair,2)        
    temp = Stat.IEG{ind_GOI,k};
    info_GOI.log_pval_Multi(k,:) = temp(1,:);
    info_GOI.Avg_FC_Multi(k,:) = temp(2,:);    
end
info_GOI.log_pval_Multi(isnan(info_GOI.Avg_FC_Multi)) = nan;

info_GOI.Avg_FC_MERFISH = nan(length(cluster_label),2);
info_GOI.log_pval_MERFISH = nan(length(cluster_label),2);
tmp_p_UP = []; tmp_p_DOWN = [];
tmp_p_UP_p = []; tmp_p_DOWN_p = [];
for m=1:length(Beh_label)
    tmp_p_UP = [tmp_p_UP IEGs_UP{m,2}(:,ind_GOI)]; 
    tmp_p_DOWN = [tmp_p_DOWN IEGs_DOWN{m,2}(:,ind_GOI)]; 
    tmp_p_UP_p = [tmp_p_UP_p IEGs_UP{m,3}(:,ind_GOI)];
    tmp_p_DOWN_p = [tmp_p_DOWN_p IEGs_DOWN{m,3}(:,ind_GOI)];
end
ind_UP = ~isnan(tmp_p_UP);
info_GOI.Avg_FC_MERFISH(ind_UP) = tmp_p_UP(ind_UP);
info_GOI.log_pval_MERFISH(ind_UP) = -log10(tmp_p_UP_p(ind_UP));
ind_DOWN = ~isnan(tmp_p_DOWN);
info_GOI.Avg_FC_MERFISH(ind_DOWN) = tmp_p_DOWN(ind_DOWN); 
info_GOI.log_pval_MERFISH(ind_DOWN) = -log10(tmp_p_DOWN_p(ind_DOWN));
info_GOI.Avg_FC_MERFISH = info_GOI.Avg_FC_MERFISH';
info_GOI.log_pval_MERFISH = info_GOI.log_pval_MERFISH';

cluster_label_F = intersect(cl_label,cluster_label);
[~,ib] = ismember(cluster_label_F,cl_label);
info_GOI.Avg_FC_Multi = info_GOI.Avg_FC_Multi(:,ib);
info_GOI.log_pval_Multi = info_GOI.log_pval_Multi(:,ib);
[~,ib] = ismember(cluster_label_F,cluster_label);
info_GOI.Avg_FC_MERFISH = info_GOI.Avg_FC_MERFISH(:,ib);
info_GOI.log_pval_MERFISH = info_GOI.log_pval_MERFISH(:,ib);

num_mat = cell(2,1);
for m=1:2
    sign1 = sign(info_GOI.Avg_FC_Multi(m,:));
    sign2 = sign(info_GOI.Avg_FC_MERFISH(m,:));
    ind_sign = find(sign1==sign2);

    ind1 = ~isnan(info_GOI.Avg_FC_Multi(m,:));
    ind2 = ~isnan(info_GOI.Avg_FC_MERFISH(m,:));
    ind3 = intersect(find(ind1.*ind2),ind_sign);
    ind4 = find(~ind1.*ind2);
    ind5 = find(ind1.*~ind2);
    ind6 = find(~ind1.*~ind2);

    num_mat{m}(1,1) = length(ind3);
    num_mat{m}(1,2) = length(ind5);
    num_mat{m}(2,1) = length(ind6);
    num_mat{m}(2,2) = length(cluster_label_F) - length(ind3) - length(ind5) - length(ind6);
    num_mat{m}(3,1) = length(ind3);
    num_mat{m}(3,2) = length(ind4);
    num_mat{m}(4,1) = length(ind6);
    num_mat{m}(4,2) = length(cluster_label_F) - length(ind3) - length(ind4) - length(ind6);
end
title_heatmap = ['DE-' test_use ': ' GOI ' in ' cl_res data_type];

%% ED Fig. 16c (Fos)
m=2; ind_clim = [-4 4];
clear tmp_p;
tmp_p(1,:) = info_GOI.Avg_FC_Multi(m,:);
tmp_p(2,:) = info_GOI.Avg_FC_MERFISH(m,:);
figure; h = heatmap(cluster_label_F,{'snRNA-seq','MERFISH'},tmp_p); 
grid on;
tmp_ind = brewermap([],'RdYlBu');
colormap(tmp_ind(end:-1:1,:)); clim(ind_clim);
h.MissingDataColor = [211 211 211]/256; 
h.FontSize = 12; h.FontName = 'Arial';
s = struct(h);
s.XAxis.TickLabelRotation = 90;
title(title_heatmap);

%% ED Fig. 16c (AC)
m=1; ind_clim = [-4 4];

l=7; ind_AP = 3;
fpath_AC = ['path/to/supertype_' type_label{n} '_' fname_ref '/' IEG_name{l}];       
fname = [fpath_AC '/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);

[ind_st,~] = ismember(st_id_label,cluster_label_F); 

clear tmp_p;
tmp_p = eff_size{ind_AC,1}(m,ind_st);
figure; h = heatmap(cluster_label_F,{'AC-supertype'},tmp_p); 
grid on;
tmp_ind = brewermap([],'PiYG');
colormap(tmp_ind(end:-1:1,:)); clim(ind_clim);
h.MissingDataColor = [211 211 211]/256; 
h.FontSize = 12; h.FontName = 'Arial';
s = struct(h);
s.XAxis.TickLabelRotation = 90;
title(['AC-st for ' Beh_label{m}]);
