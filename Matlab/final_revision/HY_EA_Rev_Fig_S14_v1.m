% HY_EA_Rev_Fig_S14_v1.m
% Final revision, Extended Data Fig. 11: agreement between the cell-level and replicate-level
% calls (AS_activity_compare), and numbers of upregulated IEGs in activated vs. other clusters.
% Needs the workspace of HY_EA_submission_4_pre_v2.m and the DEG results (Stat_<level>.mat).
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% case #10 (AS_PCA_all / IEG-6 / cluster / glass1)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_vs_HVG_IEG_6_cl_animal_glass1";

%% case #1 (AS_PCA_all / IEG-6 / supertype / glass1)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_mincellrep5_numst20_numb25_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_mincellrep5_numst20_numb25_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_vs_HVG_IEG_6_st_animal_glass1";

%% Compare AS_activity results: part 2
addpath(fullfile(fpath, "Analysis/Activity_score/AS_v2"));
assert(contains(which('AS_activity_compare'), 'AS_v2'), 'AS_v2 is not first on the path')

ind_beh = [1 2 4 9 5 6 8]; 
d0  = fullfile(fpath, "Analysis/Activity_score/AS_v2/results/All");
dir_old = fullfile(d0, Type_AS_1);
dir_new = fullfile(d0, Type_AS_2);
fpath_cmp = fullfile(fpath, "Analysis/Activity_score/AS_v2/results/AS_activity_compare");   % files go to <fpath_cmp>/compare_<tag>/

C = AS_activity_compare([dir_old, dir_new], 'labels', Type_label, ...
    'contrasts', ind_beh, 'out_dir', fpath_cmp, 'tag', Type_tag);
C.pairwise        % overall agreement (kappa, Jaccard, rho, counts)
C.by_contrast     % the same per contrast
save(fullfile(fpath_cmp,"compare_" + Type_tag,'C.mat'),"C");

%%
cl_res_all = {'subclass','supertype','cluster'};
cl_level_all = {'sc','st','cl'}; 
ind_beh = [1 2 4 9 5 6 8];
thr_AS_eff = 1; 

%% DE Analysis w/ adjusted IEG sets 
ind_cl = 3;
cl_level = cl_level_all{ind_cl};
cl_res = cl_res_all{ind_cl};
AS_cl_id_label = eval([cl_level '_act.id_label']);
AS_cl_id = eval([cl_level '_act.id']);

load([fpath '/Analysis/DEG/' fname_post '/Stat_' cl_res '.mat']);

Type_mode = 'cell_original';
GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_PCA_all'; 
thr_con = 'glass1'; num_con = 'numst20_numb15'; 

fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results'];
fpath_AS = [fpath_out '/All/' Type_AS,...
    '/' Type_mode '_' cl_res '_' thr_con '_' num_con '_as-' AS_ver '_gs-' GOI '/' ];

all_cl_id_label = intersect(DE_cl_id_label,AS_cl_id_label);

eff_size = NaN(length(all_cl_id_label),length(ind_beh));
tmp = readtable([fpath_AS 'glass_delta_sig.csv']);
[ia,ib] = ismember(tmp.unit_label,all_cl_id_label); length(find(ia==0))
eff_size(ib(ia),:) = table2array(tmp(ia,ind_beh+5)); 

num_UP = zeros(length(all_cl_id_label),length(ind_beh));
[ia,ib] = ismember(DE_cl_id_label,all_cl_id_label); length(find(ia==0))
num_UP(ib(ia),:) = num.IEG_UP(ind_beh,ia)'; 

ind1 = find(eff_size>thr_AS_eff); 
% ind1 = find(~isnan(eff_size));
ind2 = setdiff(1:(size(eff_size,1)*size(eff_size,2)),ind1);
x1 = num_UP(ind1); xx1 = num_UP(ind2)';

%% Per behavior
x_beh = cell(size(eff_size,2),2); x_beh_prob = cell(size(eff_size,2),2);
for i=1:size(eff_size,2)
    ind1 = find(eff_size(:,i)>thr_AS_eff);
    ind2 = setdiff(1:size(eff_size,1),ind1);
    x_beh{i,1} = num_UP(ind1,i);
    x_beh{i,2} = num_UP(ind2,i);
    % x_beh{i,1} = tmp_UP(tmp_eff_size(:,i)>thr_eff,i);
    % x_beh{i,2} = tmp_UP(isnan(tmp_p_val_log(:,i)),i);
    % x_beh_prob{i,1} = tmp_UP_prop(eff_size(:,i)>thr_eff,i);
    % x_beh_prob{i,2} = tmp_UP_prop(isnan(tmp_p_val_log(:,i)),i);
end
% x1 = cell2mat(x_beh(:,1)); xx1 = cell2mat(x_beh(:,2));

