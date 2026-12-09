% HY_EA_Rev_Fig_S19_v1_short.m
% Final revision, Extended Data Fig. 16c-d and Supplementary Table 12: Fos DE in behavior MERFISH
% (Wilcoxon rank-sum test; adjusted P < 0.01, |log2 FC| > 1) compared with the snRNA-seq DEGs
% (edgeR) and the activity scores. Needs the workspace of HY_EA_submission_4_pre_v2.m.
% The code below is lines 1-262 of HY_EA_Rev_Fig_S19_v1.m (October 2026). Its remaining lines (a
% subclass colour strip and further comparisons with the activity scores and edgeR DEGs) are left out.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% Input
GOI_new = 'Fos';
scVI_ver = 'AIT21_Mfish';

cl_res = 'supertype';
data_type = 'rf_filtered';

tmp = readtable([fpath_pre '/Figures/scratch/Data/cell_type_info/' scVI_ver '.MERFISH_' cl_res '_' data_type '.csv'],'ReadVariableNames',1);
cluster_label = tmp.x; 

ind_beh_pair = [1 1 2;2 3 3]; 

%% DE - MAST or wilcox
tic;
thr_p_adj = 0.01; thr_log2FC = log2(2); 
test_use = 'wilcox';
% test_use = 'MAST';

% fpath_DE = [fpath '/Analysis/DEG/MERFISH/' scVI_ver '.MERFISH_' cl_res '_' test_use '_' data_type];
fpath_DE = [fpath '/Analysis/DEG/MERFISH/' scVI_ver '.MERFISH_' cl_res '_' test_use '_' data_type '_sub'];
% fpath_DE = [fpath '/Analysis/DEG/MERFISH/' scVI_ver '.MERFISH_' cl_res '_' test_use '_' data_type '_no_Rep'];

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
        fname_DE = [fpath_DE '/' cluster_label{k} '_' num2str(ind_beh_pair(1,m)) '_' num2str(ind_beh_pair(2,m)) '.csv'];
        fid = fopen(fname_DE);
        if fid ~= -1
            DE_result = readtable(fname_DE,'ReadVariableNames',1);
            DE_result.Properties.VariableNames{1} = 'genes';
            % DE_result.genes = DE_result.X;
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
            fclose(fid);
        end        
    end
end

num_IEGs_DOWN = -num_IEGs_DOWN; num_IEGs_r_DOWN = -num_IEGs_r_DOWN;   
toc;

%% Comparisons (w/ Behavior + Multiome)
clear info_GOI*;
load([fpath '/Analysis/DEG/' fname_post '/Stat_' cl_res '.mat']);

cl_label_mFISH = cluster_label;

info_DEG_all = readtable([fpath '/Analysis/DEG/' fname_post,...
    '/pseudobulk_edgeR_st_LRT_summary.csv']);

[~,ind_GOI] = ismember(GOI_new,IEGs); 
cl_label_all = cell(1,2);
% for k=1:size(ind_beh_pair,2)        
for k=1:2
    ind_BOI = strcmp(info_DEG_all.contrast,Beh_label{k});
    cl_label_all{k} = unique(info_DEG_all.cell_type(ind_BOI));
    cl_label_all{k} = intersect(cl_label_all{k},cl_label_mFISH);
    temp = Stat.IEG{ind_GOI,k};
    [ia,ib] = ismember(cl_label_all{k},DE_cl_id_label);
    info_GOI.log_pval_Multi{k} = nan(1,length(cl_label_all{k}));
    info_GOI.Avg_FC_Multi{k} = nan(1,length(cl_label_all{k}));
    info_GOI.log_pval_Multi{k}(ia) = temp(1,ib(ia));
    info_GOI.Avg_FC_Multi{k}(ia) = temp(2,ib(ia));   
    info_GOI.log_pval_Multi{k}(isnan(info_GOI.Avg_FC_Multi{k})) = nan;
end

info_GOI.Avg_FC_MERFISH = nan(length(cluster_label),2);
info_GOI.log_pval_MERFISH = nan(length(cluster_label),2);
tmp_p_UP = []; tmp_p_DOWN = [];
tmp_p_UP_p = []; tmp_p_DOWN_p = [];
% for m=1:length(Beh_label)
for m=1:2
% for m=2:3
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

info_GOI.Avg_FC_MERFISH_new = cell(1,2);
info_GOI.log_pval_MERFISH_new = cell(1,2);
num_mat = cell(2,1);
for m=1:2
    cluster_label_F = intersect(cl_label_all{m},cluster_label);
    [~,ib] = ismember(cluster_label_F,cluster_label);
    info_GOI.Avg_FC_MERFISH_new{m} = info_GOI.Avg_FC_MERFISH(m,ib);
    info_GOI.log_pval_MERFISH_new{m} = info_GOI.log_pval_MERFISH(m,ib);

    sign1 = sign(info_GOI.Avg_FC_Multi{m});
    sign2 = sign(info_GOI.Avg_FC_MERFISH_new{m});
    ind_sign = find(sign1==sign2);

    ind1 = ~isnan(info_GOI.Avg_FC_Multi{m});
    ind2 = ~isnan(info_GOI.Avg_FC_MERFISH_new{m});
    ind3 = intersect(find(ind1.*ind2),ind_sign);
    % ind3 = setdiff(find(ind1.*ind2),ind_sign);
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
% num_mat_DE = num_mat;
title_heatmap = ['DE-' test_use ': ' GOI_new ' in ' cl_res data_type];
disp(num_mat{1}); 
disp(num_mat{2});
disp(min(abs(info_GOI.Avg_FC_Multi{1}))); 
disp(min(abs(info_GOI.Avg_FC_MERFISH_new{1})));
disp(min(abs(info_GOI.Avg_FC_Multi{2}))); 
disp(min(abs(info_GOI.Avg_FC_MERFISH_new{2})));

%% ED Fig.19c (Fos)
cl_label_F = intersect(cl_label_all{1},cl_label_all{2});
m=2; ind_clim = [-4 4];
tmp_p = nan(2,length(cl_label_F));
[~,ind_cl] = ismember(cl_label_F,cl_label_all{m});
tmp_p(1,:) = info_GOI.Avg_FC_Multi{m}(ind_cl);
tmp_p(2,:) = info_GOI.Avg_FC_MERFISH_new{m}(ind_cl);
figure; h = heatmap(cl_label_F,{'snRNA-seq','MERFISH'},tmp_p); 
grid on;
tmp_ind = brewermap([],'RdYlBu');
colormap(tmp_ind(end:-1:1,:)); clim(ind_clim);
h.MissingDataColor = [211 211 211]/256; 
h.FontSize = 12; h.FontName = 'Arial';
s = struct(h);
s.XAxis.TickLabelRotation = 90;
title(title_heatmap);

%% Table S12
fpath_out = [fpath '/Tables/S12'];

m=1;
T = [array2table(cl_label_all{m}, 'VariableNames', {'supertype_id_label'}), ...
    array2table([info_GOI.Avg_FC_Multi{m}' info_GOI.log_pval_Multi{m}'],...
    'VariableNames', {'Avg_FC','log_pval'})];
writetable(T, [fpath_out '/Multi_' Behavior{m+1} '.csv']);

T = [array2table(cl_label_all{m}, 'VariableNames', {'supertype_id_label'}), ...
    array2table([info_GOI.Avg_FC_MERFISH_new{m}' info_GOI.log_pval_MERFISH_new{m}'],...
    'VariableNames', {'Avg_FC','log_pval'})];
writetable(T, [fpath_out '/MERFISH_' Behavior{m+1} '.csv']);

%% ED Fig.19c (AS)
m=2; ind_clim = [-4 4];

Type_mode = 'cell_original';
GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_PCA_all'; 
thr_con = 'glass1'; num_con = 'numst20_numb15'; clim_max = 4;
cl_level = 'supertype'; ref_cl_id = st_act.id; ref_cl_id_label = st_act.id_label;

fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results'];
fpath_AS = [fpath_out '/All/' Type_AS,...
    '/' Type_mode '_' cl_level '_' thr_con '_' num_con '_as-' AS_ver '_gs-' GOI '/' ];

eff_size = NaN(size(ind_beh_pair,2),length(ref_cl_id));
tmp = readtable([fpath_AS 'glass_delta_sig.csv']);
[ia,ib] = ismember(tmp.unit_label,ref_cl_id_label);
eff_size(:,ib(ia)) = table2array(tmp(ia,6:8))'; 
[ia,ib] = ismember(cl_label_F,ref_cl_id_label); 

tmp_p = nan(2,length(cl_label_F));
tmp_p(:,ia) = eff_size(1:2,ib(ia));
figure; h = heatmap(cl_label_F,{'AC-supertype'},tmp_p(m,:)); 
grid on;
% tmp_ind = brewermap([],'PuOr');
% tmp_ind = brewermap([],'PiYG');
tmp_ind = brewermap([],'RdYlBu');
colormap(tmp_ind(end:-1:1,:)); clim(ind_clim);
h.MissingDataColor = [211 211 211]/256; 
h.FontSize = 12; h.FontName = 'Arial';
s = struct(h);
s.XAxis.TickLabelRotation = 90;
title(['AC-st for ' Beh_label{m}]);
