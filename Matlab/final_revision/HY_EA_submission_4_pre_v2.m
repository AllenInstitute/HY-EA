% HY_EA_submission_4_pre_v2.m
% Final revision: MATLAB setup for the activity-score drivers (metadata of the neurons in the
% behavior snRNA-seq data with the labels from the 6,000-HVG scVI run, taxonomy, colors, behavior
% contrasts, IEG sets). Run it first; run_AS_activity_v2.m uses its workspace.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% Load metadata
% fname.dat = 'F'; fname.scVI = 'HVG_s'; fname.scVI_model = 'xlarge';
fname.dat = 'F'; fname.scVI = 'HVG'; fname.scVI_model = 'xlarge';
% fname.dat = 'F'; fname.scVI = 'marker'; fname.scVI_model = 'xlarge';
fname_post = [fname.dat '_' fname.scVI_model '_' fname.scVI];

n=3; type_label = {'HANN','knn','rf'};

fpath_pre = 'path/to/2023_HY-EA/submission_2';
fpath = 'path/to/2023_HY-EA/submission_4';
% cl_df = readtable([fpath_pre '/Materials/Archive/WB.cl.df.v9_2023_09_22.csv']);
cl_df = readtable([fpath_pre '/Materials/WMB_Taxonomy_AIT21.xlsx']);

cl_df_clean = cl_df(~strcmp(cl_df.class_label,'LQ'),:);
colors.class = readtable([fpath_pre '/Materials/WB_colorpal - classes.csv']);
colors.sc = readtable([fpath_pre '/Materials/WB_colorpal - subclasses.csv']);
colors.st = readtable([fpath_pre '/Materials/WB_colorpal - supertypes.csv']);
colors.cl = readtable([fpath_pre '/Materials/WB_colorpal - clusters.csv']);

fname.meta = [fpath '/Analysis/csv/meta_Neuron_scVI.HY_EA_' fname_post '.csv'];
meta_info = readtable(fname.meta);
% meta_info.Properties.VariableNames{1} = 'sample_id';

meta_sc_id_label = meta_info.([type_label{n} '_AIT21_subclass_id_label']);
meta_st_id_label = meta_info.([type_label{n} '_AIT21_supertype_id_label']);
meta_cl_id_label = meta_info.([type_label{n} '_AIT21_cluster_id_label']);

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
Beh_label = cell(1,size(ind_beh_pair,2)); Beh_label_disp = cell(1,size(ind_beh_pair,2));
for i=1:size(ind_beh_pair,2)
    Beh_label{i} = [Behavior{ind_beh_pair(2,i)} ' vs ' Behavior{ind_beh_pair(1,i)}];
    Beh_label_disp{i} = [Behavior_disp{ind_beh_pair(2,i)} ' vs ' Behavior_disp{ind_beh_pair(1,i)}];
end
meta_Beh = meta_info.Exp_condition_F;
[~,ib] = ismember(meta_Beh,Behavior);
meta_Beh_disp = Behavior_disp(ib);
meta_info.Beh_disp = meta_Beh_disp';
Beh_group = {[1 2 3],[4 5],[6 7],[8 9 10],[11 12]};

meta_Beh_d = cell(length(Behavior),1);
for i=1:length(Behavior)
    meta_Beh_d{i} = find(strcmp(meta_Beh,Behavior{i}));
end

AP_name = {'Anterior','Posterior','All'};
roi.levels = {'ROI-1','ROI-2','ROI-3','ROI-4'};
[~,meta_roi_AP] = ismember(meta_info.roi_AP,AP_name(1:2));
[~,meta_roi_d] = ismember(meta_info.roi_d,roi.levels);

%% Subclass/Supertype/Cluster info
ind_AP = 3; min_nCell_cl = 30;
clear sc_act st_act cl_act cl; 

fname.sc_file = [fpath '/Analysis/csv/cell_type_info/' fname_post '/sc.df.act_' type_label{n} '.csv'];
tmp = readtable(fname.sc_file);
sc_act.id = tmp.subclass_id; sc_act.label = tmp.subclass_label; sc_act.id_label = tmp.subclass_id_label;
sc_act.color = tmp.subclass_color;

fname.st_file = [fpath '/Analysis/csv/cell_type_info/' fname_post '/st.df.act_' type_label{n} '.csv'];
tmp = readtable(fname.st_file);
st_act.id = tmp.supertype_id; st_act.label = tmp.supertype_label; st_act.id_label = tmp.supertype_id_label;
st_act.color = tmp.supertype_color; st_act.color_new = tmp.supertype_color_new;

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

% T = table(cl_act.id,cl_act.id_label,'VariableNames',{'cluster_id','cluster_id_label'}); 
% writetable(T,[fpath '/Analysis/csv/cell_type_info/' fname_post '/cl.df.act_' type_label{n} '.csv']);

%% Other info
ind_IEG = 6; thr_num_cl = 10; thr_num_st = 20; thr_num_b = 15; 
sc_act.fname = replace(sc_act.id_label,'/','-');
st_act.fname = replace(st_act.id_label,'/','-');
cl_act.fname = replace(cl_act.id_label,'/','-');

IEG_name = ["rPRG_T","rPRG_H","IEG_Kim","rPRG_T_dPRG_T","rPRG_T_rPRG_H",...
    "rPRG_T_rPRG_H_dPRG_T","rPRG_T_rPRG_H_IEG_Kim","rPRG_T_rPRG_H_dPRG_T_IEG_Kim"];

IEGs = table2cell(readtable(['path/to/IEG_set/' IEG_name{ind_IEG} '.txt'],'ReadVariableNames',0)); 
IEGs_r = table2array(readtable('path/to/IEG_set/Tyssowski_1.txt','ReadVariableNames',0));
IEGs_r_sorted = {'Fos','Fosb','Junb','Nr4a1','Egr1','Egr2','Egr3','Egr4',...
    'Arc','Btg2','Dusp1','Dusp5','Ier2','Gadd45g','Npas4','Amigo3','Klf4','Maff','Ppp1r15a'};
tmp = readtable([fpath_pre '/Materials/Smith_et_al_2019/elife-47889-supp4-v2.csv'],ReadRowNames=true,ReadVariableNames=true);
Gene_NP = table2array(tmp(2:end,1));
tmp = readtable([fpath_pre '/Materials/Smith_et_al_2019/elife-47889-supp5-v2.csv']);
Gene_NPR = table2array(tmp(4:end,1));

%% Sex-specific 
ind1 = find(strcmp(cl_df_clean.sex_bias,"sex-specific"));
ind2 = find(strcmp(cl_df_clean.sex_bias,"sex-dominant"));
ind_sex = union(ind1,ind2);
cl_df_sex =  cl_df_clean(ind_sex,:);
cl_sex = cl_df_clean.cluster_id_label(ind_sex);

class_id_sex = cl_df_clean.class_id(ind_sex);
class_id_label = unique(cl_df_clean.class_id_label);
[~,ind_class_cl] = ismember(cl_df_clean.class_id_label,class_id_label);
num_cl_sex = zeros(length(class_id_label),2);
for i=1:length(ind_sex)
    if cl_df_clean.F(ind_sex(i)) > cl_df_clean.M(ind_sex(i))
        num_cl_sex(class_id_sex(i),2) = num_cl_sex(class_id_sex(i),2) + 1;
    else
        num_cl_sex(class_id_sex(i),1) = num_cl_sex(class_id_sex(i),1) + 1;
    end
end
prob_cl_sex = zeros(length(class_id_label),2);
for i=1:length(class_id_label)
    prob_cl_sex(i,:) = num_cl_sex(i,:)/length(find(ind_class_cl == i))*100;
end

[ia,~] = ismember(cl_df_sex.class_id,11:16);
cl_df_sex = cl_df_sex(ia,:);
ind_M = cl_df_sex.M > cl_df_sex.F; ind_F = cl_df_sex.M < cl_df_sex.F;
cl_sex_M = cl_df_sex.cluster_id(ind_M); cl_sex_F = cl_df_sex.cluster_id(ind_F);

tmp = [cl_df_sex.M(ind_M) cl_df_sex.F(ind_M)];
tmp = [cl_df_sex.M(ind_F) cl_df_sex.F(ind_F)];