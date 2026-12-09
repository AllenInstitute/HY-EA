% run_AS_activity_NN.m
% Final revision: differential activity-score analysis of non-neuronal cells with Matlab/AS_v2
% (loads its own metadata), dot plots and table export. Sections are run interactively.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% Load metadata
fname.dat = 'F';
% fname.dat = 'All'; 

n=1; type_label = {'HANN','knn','rf'};

fpath_pre = 'path/to/2023_HY-EA/submission_2';
fpath = 'path/to/2023_HY-EA/submission_4';
% cl_df = readtable([fpath_pre '/Materials/Archive/WB.cl.df.v9_2023_09_22.csv']);
cl_df = readtable([fpath_pre '/Materials/WMB_Taxonomy_AIT21.xlsx']);

cl_df_clean = cl_df(~strcmp(cl_df.class_label,'LQ'),:);
colors.class = readtable([fpath_pre '/Materials/WB_colorpal - classes.csv']);
colors.sc = readtable([fpath_pre '/Materials/WB_colorpal - subclasses.csv']);
colors.st = readtable([fpath_pre '/Materials/WB_colorpal - supertypes.csv']);
colors.cl = readtable([fpath_pre '/Materials/WB_colorpal - clusters.csv']);

% tmp = readtable('path/to/IEG_set/rPRG_T_rPRG_H.txt',...
%     'ReadVariableNames',false);
% IEGs = table2array(tmp);

fname.meta = [fpath '/Analysis/csv/meta_NN_F.HY_EA_' fname.dat '.csv'];
meta_info_all = readtable(fname.meta);
% meta_info_all.Properties.VariableNames{1} = 'sample_id';

meta_sc_id_label = meta_info_all.([type_label{n} '_AIT21_subclass_id_label']);
meta_st_id_label = meta_info_all.([type_label{n} '_AIT21_supertype_id_label']);
meta_cl_id_label = meta_info_all.([type_label{n} '_AIT21_cluster_id_label']);

% Behavior = {'Control_M','Attack_M','Sexual_M','Control_F','Sexual_F',...
%     'Control_Fear','Fear_strong','Control_Feeding','Fasting','Re-fed_0.5',...
%     'Control_Mother','Maternal_Aggression'};
ind_beh_pair = [1 1 2 4 6 8 8 9 11;2 3 3 5 7 9 10 10 12]; 
Behavior = {'Control_M','Attack_M','Sexual_M','Control_F','Sexual_F',...
    'Control_Fear','Fear_strong','Control_Feeding','Fasting','Re-fed_0.5',...
    'Control_Mother','Maternal_Aggression'};
% Behavior_disp = replace(Behavior,'_','-');
Behavior_disp = {'Control-M','Attack-M','Sexual-M','Control-F','Sexual-F',...
    'Control-Fear','Predator Fear','Control-Feeding','Fasting','Fasting + Re-fed',...
    'Control-Mom','Attack-Mom'};
Behavior_disp_all =join([string(Behavior_disp(ind_beh_pair(2,:)))' string(Behavior_disp(ind_beh_pair(1,:)))']," vs. ");
% ind_beh_pair = [1 1 2 4 6 8 8 9;2 3 3 5 7 9 10 10]; 
% ind_beh_pair = [1 1 2 4 6 8 8 9 11;2 3 3 5 7 9 10 10 12]; 
% ind_beh_pair = [1 1 4 6 8 8;2 3 5 7 9 10]; 
% ind_beh_pair = [1 1;2 3]; 
Beh_label = cell(1,size(ind_beh_pair,2));
for i=1:size(ind_beh_pair,2)
    Beh_label{i} = [Behavior_disp{ind_beh_pair(2,i)} ' vs ' Behavior_disp{ind_beh_pair(1,i)}];
end
meta_Beh = meta_info_all.Exp_condition_F;
[~,ib] = ismember(meta_Beh,Behavior);
meta_Beh_disp = Behavior_disp(ib);
meta_info_all.Beh_disp = meta_Beh_disp';
Beh_group = {[1 2 3],[4 5],[6 7],[8 9 10],[11 12]};

meta_Beh_d = cell(length(Behavior),1);
for i=1:length(Behavior)
    meta_Beh_d{i} = find(strcmp(meta_Beh,Behavior{i}));
end

roi_d.levels = {'ROI-1','ROI-2','ROI-3','ROI-4'};
[~,meta_roi_AP] = ismember(meta_info_all.roi_AP,{'Anterior','Posterior'});
[~,meta_roi_d] = ismember(meta_info_all.roi_d,roi_d.levels);

%% Subclass/Supertype/Cluster info
thr_num_cl = 10; thr_num_st = 20; thr_num_b = 15; min_nCell_cl = 100;
clear sc_act st_act cl_act cl; 

fname.sc_file = [fpath '/Analysis/csv/cell_type_info/NN_' fname.dat '/sc.df.act.NN_' type_label{n} '.csv'];
tmp = readtable(fname.sc_file);
sc_act.id = tmp.subclass_id; sc_act.label = tmp.subclass_label; sc_act.id_label = tmp.subclass_id_label;
sc_act.color = tmp.subclass_color;

fname.st_file = [fpath '/Analysis/csv/cell_type_info/NN_' fname.dat '/st.df.act.NN_' type_label{n} '.csv'];
tmp = readtable(fname.st_file);
st_act.id = tmp.supertype_id; st_act.label = tmp.supertype_label; st_act.id_label = tmp.supertype_id_label;
st_act.color = tmp.supertype_color; st_act.color_new = tmp.supertype_color_new;

clear cl; 
[ia,ib] = ismember(cl_df_clean.supertype_id_label,st_act.id_label);
cl.id = cl_df_clean.cluster_id(ia); cl.id_label = cl_df_clean.cluster_id_label(ia);
cl.fname = cellfun(@(x) strrep(x,'/','-'),cl.id_label,'UniformOutput',false);
cl.freq = zeros(length(cl.id_label),length(Behavior));
[ia,ib] = ismember(meta_cl_id_label,cl.id_label); ind_cl = ib(ia); ind_cell = find(ia);
for i=1:length(cl.id_label)
    tmp_ind = find(ind_cl == i);    
    for j=1:length(Behavior)
        cl.freq(i,j) = length(intersect(meta_Beh_d{j},ind_cell(tmp_ind)));
    end
end

cl.nCell = sum(cl.freq,2);
% histogram(cl.nCell,200);
ind_cluster = cl.nCell > min_nCell_cl;

cl_id = cl.id(ind_cluster); 
cl_id_label = cl.id_label(ind_cluster);  cl_freq = cl.freq(ind_cluster,:);

[ia,~] = ismember(cl_df_clean.supertype_id,st_act.id); 
cl_act.id = cl_df_clean.cluster_id(ia); 
cl_act.id = intersect(cl_act.id,cl_id);
cl_act.id_label = cl_df_clean.cluster_id_label(ia); 
cl_act.id_label = intersect(cl_act.id_label,cl_id_label);
[~,ib] = ismember(cl_act.id,cl_id); temp_cl_freq_all = cl_freq(ib,:)';

%% Other info for Activity score
thr_num_cl = 10; thr_num_st = 20; thr_num_b = 15; 
sc_act.fname = replace(sc_act.id_label,'/','-');
st_act.fname = replace(st_act.id_label,'/','-');
cl_act.fname = replace(cl_act.id_label,'/','-');
st_act.fname_l = replace(st_act.fname,'_','-');
cl_act.fname_l = replace(cl_act.fname,'_','-');
fname_roi = {'All','ROI-1','ROI-2','ROI-3','ROI-4'}; num_roi = length(fname_roi);

IEG_name = ["rPRG_T","rPRG_H","IEG_Kim","rPRG_T_dPRG_T","rPRG_T_rPRG_H",...
    "rPRG_T_rPRG_H_dPRG_T","rPRG_T_rPRG_H_IEG_Kim","rPRG_T_rPRG_H_dPRG_T_IEG_Kim"];

IEGs = table2cell(readtable(['path/to/IEG_set/' IEG_name{l} '.txt'],'ReadVariableNames',0)); 
IEGs_r = table2array(readtable('path/to/IEG_set/Tyssowski_1.txt','ReadVariableNames',0));
IEGs_r_sorted = {'Fos','Fosb','Junb','Nr4a1','Egr1','Egr2','Egr3','Egr4',...
    'Arc','Btg2','Dusp1','Dusp5','Ier2','Gadd45g','Npas4','Amigo3','Klf4','Maff','Ppp1r15a'};
tmp = readtable([fpath_pre '/Materials/Smith_et_al_2019/elife-47889-supp4-v2.csv'],ReadRowNames=true,ReadVariableNames=true);
Gene_NP = table2array(tmp(2:end,1));
tmp = readtable([fpath_pre '/Materials/Smith_et_al_2019/elife-47889-supp5-v2.csv']);
Gene_NPR = table2array(tmp(4:end,1));

%% Compute/plot AS
fpath_AS_pre = [fpath '/Analysis/Activity_score/st_' type_label{n} '_NN_' fname.dat '_All'];
fname.meta_d = fname.meta;

% ind_roi_d = 1;
% fname.meta_d = [fpath '/Analysis/csv/meta_NN_F.HY_EA_' fname.dat '_' roi_d.levels{ind_roi_d} '.csv'];
% fpath_AS_pre = [fpath '/Analysis/Activity_score/st_' type_label{n} '_NN_' fname.dat '_' roi_d.levels{ind_roi_d}];

addpath(fullfile(fpath,"Analysis/Activity_score/AS_v2"));   % put the AS_v1 code first on the path
% fpath_out = [fpath,'/Analysis/Activity_score/AS_v1/results/' AS_ver];
fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results/NN'];

GOI = 'rPRG_T_rPRG_H_dPRG_T'; %IEG-6
Type_AS = 'AS_PCA_all';
Type_mode = 'cell_original'; type_FDR = "BH";
% Type_mode = "animal_ttest"; type_FDR = "none";
cl_level = "cluster";
% cl_level = "supertype";
thr_p_val = 0.05; 
thr_eff = 1; 

% AS computed from all ROIs
R = AS_activity(Type_AS, Type_mode, thr_eff, 'type_label', type_label{n},...
    'p_adjust', type_FDR, 'alpha', thr_p_val, 'gene_sets', GOI, ...
    'level', cl_level, 'as_dir', fpath_AS_pre, 'out_dir', fpath_out, ...
    'meta_file', fname.meta_d, 'st_file', fname.st_file,...
    'min_cells_replicate', 3);

% % AS computed from all ROIs
% R = AS_activity(Type_AS, Type_mode, thr_eff, 'type_label', type_label{n},...
%     'p_adjust', type_FDR, 'alpha', thr_p_val, 'gene_sets', GOI, ...
%     'level', cl_level, 'as_dir', fpath_AS_pre, 'out_dir', fpath_out, ...
%     'meta_file', fname.meta, 'st_file', fname.st_file,...
%     'min_cells_replicate', 3, 'roi_d', ind_roi_d);

%% Dotplots for Activity score - Part #1
ind_roi_d = 4; fig_title = [roi_d.levels{ind_roi_d} ' - ' Type_mode];
% Type_mode = 'cell_original';
Type_mode = 'animal_ttest';
GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_' type_label{n} '_NN_' fname.dat '_' roi_d.levels{ind_roi_d}]; 
Type_AS = 'AS_PCA_all'; thr_con = 'glass1'; clim_max = 4;
num_con = 'numst20_numb15_HANN_st-st.df.act.NN_HANN'; cl_level = 'cluster'; 
ref_cl_id = cl_act.id; ref_cl_id_label = cl_act.id_label;

% fig_title = ['All - ' Type_mode];
% Type_mode = 'cell_original';
% % Type_mode = 'animal_ttest';
% GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_' type_label{n} '_NN_' fname.dat '_All']; 
% Type_AS = 'AS_PCA_all'; thr_con = 'glass1'; clim_max = 4;
% num_con = 'numst20_numb15_HANN_st-st.df.act.NN_HANN'; cl_level = 'cluster'; 
% ref_cl_id = cl_act.id; ref_cl_id_label = cl_act.id_label;

fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results/NN/All'];
fpath_AS = [fpath_out '/' Type_AS '/' Type_mode '_',...
    cl_level '_' thr_con '_' num_con '_as-' AS_ver '_gs-' GOI '/' ];

log_FDR = zeros(size(ind_beh_pair,2),length(ref_cl_id));
if strcmp(Type_mode,'animal_ttest')
    tmp = readtable([fpath_AS 'pvalue_sig.csv']);
else
    tmp = readtable([fpath_AS 'FDR_sig.csv']);
end
[ia,ib] = ismember(tmp.unit_label,ref_cl_id_label); disp(length(find(ia==0))); 
log_FDR(:,ib(ia)) = table2array(tmp(ia,6:14))'; 
log_FDR(~isnan(log_FDR)) = -log10(log_FDR(~isnan(log_FDR))); 
log_FDR_sig = log_FDR; log_FDR(isnan(log_FDR)) = 0;

eff_size = NaN(size(ind_beh_pair,2),length(ref_cl_id));
tmp = readtable([fpath_AS 'glass_delta_sig.csv']);
[ia,ib] = ismember(tmp.unit_label,ref_cl_id_label);
eff_size(:,ib(ia)) = table2array(tmp(ia,6:14))'; 

% Part #2 (dotplot)
%cluster
% temp_cl_id_all = [5209:5313]; 
temp_cl_id_all = [5209:5212 5214 5215 5218 5220 5224:5227 5237:5239 5245:5253 5255:5258,...
    5262 5266:5270 5272 5273 5275 5276 5279:5287 5293:5299 5301 5304 5309:5313]; %Fig_S16

%supertype
% temp_cl_id = st_act.id

ind_beh = [1 2 4 9 5 6 8]; 
% ind_beh = [1 2 4 5 6 8 9]; 
ind_clim = [-clim_max clim_max]; 

tmp = readtable([fpath '/Figures/scratch/Fig_3/csv/plot_palette_act.csv']);
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable([fpath '/Figures/scratch/Fig_3/csv/plot_palette_inh.csv']);
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_1(end:-1:1);color_ref_2];
ind_cm = hex2rgb(color_ref); 

temp_cl_id = intersect(temp_cl_id_all,ref_cl_id,'stable');
[ind_cl_TF,ind_cl_ref] = ismember(temp_cl_id,ref_cl_id);
tmp_eff = NaN(length(ind_beh),length(temp_cl_id)); tmp_fdr = zeros(length(ind_beh),length(temp_cl_id));

tmp_eff(:,ind_cl_TF) = eff_size(ind_beh,ind_cl_ref(ind_cl_TF)); 
% tmp_fdr(:,ind_cl_TF) = log_FDR(ind_beh,ind_cl_ref(ind_cl_TF)); 
tmp_fdr(:,ind_cl_TF) = sqrt(log_FDR(ind_beh,ind_cl_ref(ind_cl_TF))); 

num_beh = length(ind_beh); num_cl = length(temp_cl_id);
Czero = 0.01; Fscale = 50; y_space = 2;

Px = zeros(1,num_beh*num_cl); 
Py = zeros(1,num_beh*num_cl); 
Pz = zeros(1,num_beh*num_cl);
Pc = zeros(1,num_beh*num_cl);
count = 0;
for i=1:num_beh
    Px(count+1:count+num_cl) = 1:num_cl;
    Py(count+1:count+num_cl) = num_beh-i+1;
    Pz(count+1:count+num_cl) = fix(Fscale*tmp_fdr(i,:))+Czero;
    Pc(count+1:count+num_cl) = tmp_eff(i,:);
    count = count + num_cl;
end

figure; grid on;
% scatter(Px,Py,Pz,Pc,'filled','MarkerEdgeColor','k','LineWidth',0.001);
scatter(Px,Py,Pz,Pc,'filled','MarkerEdgeColor','none');
y_max = num_beh*y_space;
ylim([0 y_max]); yticks(1:y_max); xticks(1:num_cl); xlim([0 num_cl]);
ind_cm = brewermap([],'RdYlBu'); 
ind_cm = ind_cm(end:-1:1,:); colormap(ind_cm); clim(ind_clim);
xticklabels(temp_cl_id); 
title(fig_title);

figure;
Pz_con = zeros(1,num_beh*num_cl); 
Pz_con(num_cl+1) = fix(Fscale*1.5);
Pz_con(num_cl*2+1) = fix(Fscale*3);
Pz_con(num_cl*3+1) = fix(Fscale*4.5);
% Pz_con(num_cl*4+1) = fix(Fscale);
Pz_con = Pz_con+Czero;
scatter(Px,Py,Pz_con,'filled','MarkerEdgeColor','none','MarkerFaceColor','k');
ylim([0 y_max]); xlim([0 num_cl]);

%% Part #3 (file export)
% tmp_ind = brewermap([],'RdYlBu'); tmp_ind = tmp_ind(end:-1:1,:); 
% color_ref = rgb2hex(tmp_ind); 
tmp = readtable('path/to/2023_HY-EA/submission_2/Figures/scratch/Fig_3/csv/plot_palette_act.csv');
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable('path/to/2023_HY-EA/submission_2/Figures/scratch/Fig_3/csv/plot_palette_inh.csv');
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_2;color_ref_1];

clim_max = 4;
ind_clim = [-clim_max clim_max]; color_ind = linspace(ind_clim(1),ind_clim(2),length(color_ref));

AS_color = cell(size(eff_size));
for i=1:size(eff_size,1)    
    for j=1:size(eff_size,2)                
        if isnan(eff_size(i,j))
            % AS_color{i,j} = '#b3b3b3';
            AS_color{i,j} = '#d3d3d3';
        else
            if eff_size(i,j) <= ind_clim(1)
                AS_color{i,j} = color_ref(1,:);
            elseif eff_size(i,j) >= ind_clim(2)
                AS_color{i,j} = color_ref(end,:);
            else
                ind = find(color_ind>eff_size(i,j),1);
                AS_color{i,j} = color_ref(ind,:);
            end
        end
    end
end

fname_pre = [fpath '/Figures/scratch/Fig_3/csv/'];
T1 = table(ref_cl_id,ref_cl_id_label,'VariableNames',{[cl_level '_id'],[cl_level '_id_label']}); 
T2 = array2table(eff_size','VariableNames',Beh_label); T = [T1 T2];
writetable(T,[fname_pre 'AS_eff_' cl_level '.csv']);
T2 = array2table(log_FDR_sig','VariableNames',Beh_label); T = [T1 T2];
writetable(T,[fname_pre 'AS_FDR_' cl_level '.csv']);
T2 = cell2table(AS_color','VariableNames',Beh_label); T = [T1 T2];
writetable(T,[fname_pre 'AS_color_' cl_level '.csv']);


