% HY_EA_Rev_Fig_3_ED_Fig_14_step_1.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% Replaced by Matlab/final_revision/HY_EA_submission_4_pre_v2.m (the same setup for the labels of
% the 6,000-HVG scVI run, including the counts of sex-dominant clusters for Fig. 4a).
% Shared MATLAB workspace for HY_EA_Rev_ED_Fig_17.m and HY_EA_Rev_ED_Fig_19.m (taxonomy, metadata, behavior pairs, reference T-types, MERFISH ROI shares) and counts of male- and female-dominant clusters per class (Fig. 4a). Run first.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

n=3;
type_label = {'HANN','knn','rf'};

cl_df = readtable('WMB_Taxonomy_AIT21.xlsx');
cl_df_clean = cl_df(~strcmp(cl_df.class_label,'LQ'),:);
colors.class = readtable('WB_colorpal_HY-EA',sheetnames,'classes');
colors.sc = readtable('WB_colorpal_HY-EA',sheetnames,'subclasses');
colors.st = readtable('WB_colorpal_HY-EA',sheetnames,'supertypes');
colors.cl = readtable('WB_colorpal_HY-EA',sheetnames,'clusters');

meta_info = readtable('path/to/meta_NN_F.HY_EA_AIT21.csv');
% meta_info.Properties.VariableNames{1} = 'sample_id';

meta_sc_id_label = meta_info.([type_label{n} '_AIT21_subclass_id_label']);
meta_st_id_label = meta_info.([type_label{n} '_AIT21_supertype_id_label']);
meta_cl_id_label = meta_info.([type_label{n} '_AIT21_cluster_id_label']);

ind_beh_pair = [1 1 2 4 6 8 8 9 11;2 3 3 5 7 9 10 10 12]; 
Behavior = {'Control_M','Attack_M','Sexual_M','Control_F','Sexual_F',...
    'Control_Fear','Fear_strong','Control_Feeding','Fasting','Re-fed_0.5',...
    'Control_Mother','Maternal_Aggression'};

Behavior_disp = {'Control-M','Attack-M','Sexual-M','Control-F','Sexual-F',...
    'Control-Fear','Predator Fear','Control-Feeding','Fasting','Fasting + Re-fed',...
    'Control-Mom','Attack-Mom'};
Behavior_disp_all =join([string(Behavior_disp(ind_beh_pair(2,:)))' string(Behavior_disp(ind_beh_pair(1,:)))']," vs. ");

Beh_label = cell(1,size(ind_beh_pair,2));
for i=1:size(ind_beh_pair,2)
    Beh_label{i} = [Behavior_disp{ind_beh_pair(2,i)} ' vs ' Behavior_disp{ind_beh_pair(1,i)}];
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

[~,meta_roi_AP] = ismember(meta_info.roi_AP,{'Anterior','Posterior'});
[~,meta_roi_d] = ismember(meta_info.roi_d,{'ROI-1','ROI-2','ROI-3','ROI-4'});

%% Subclass/Supertype info
ind_bad_st = [50 86 178 241]; num_AC = 6; fname_ref = 'SCT_v2';

clear sc st; 
tmp = readtable(['path/to/sc.df.act_' type_label{n} '.csv'],'ReadVariableNames',1);
sc.id_label = tmp.subclass_id_label; sc.id = tmp.subclass_id; sc.label = tmp.subclass_label; 
sc.ind = cell(1,length(sc.label)); sc.freq = zeros(length(sc.label),length(Behavior));
for i=1:length(sc.id_label)
    sc.ind{i} = find(strcmp(meta_sc_id_label,sc.id_label{i}));
    sc.nCell(i) = length(sc.ind{i});
    for j=1:length(Behavior)
        sc.freq(i,j) = length(intersect(meta_Beh_d{j},sc.ind{i}));
    end
end

ind_sc = 1:length(sc.label); ind_bad = []; ind_sc = setdiff(ind_sc,ind_bad);
sc_label = sc.label(ind_sc); sc_id = sc.id(ind_sc); 
sc_id_label = sc.id_label(ind_sc);  sc_freq = sc.freq(ind_sc,:);

tmp = readtable(['path/to/st.df.act_' type_label{n} '_adj.csv'],'ReadVariableNames',1);
st.id_label = tmp.supertype_id_label; st.id = tmp.supertype_id; st.label = tmp.supertype_label; 
st.ind = cell(1,length(st.label)); st.freq = zeros(length(st.label),length(Behavior));
for i=1:length(st.id_label)
    st.ind{i} = find(strcmp(meta_st_id_label,st.id_label{i}));
    st.nCell(i) = length(st.ind{i});
    for j=1:length(Behavior)
        st.freq(i,j) = length(intersect(meta_Beh_d{j},st.ind{i}));
    end
end

ind_st = 1:length(st.label); 
ind_st = setdiff(ind_st,ind_bad_st);
st_label = st.label(ind_st); st_id = st.id(ind_st); 
st_id_label = st.id_label(ind_st);  st_freq = st.freq(ind_st,:);
st_id_label_disp = replace(st_id_label,'_','-');

%% Cluster indexing
clear cl; min_nCell_cl = 20;
[ia,ib] = ismember(cl_df_clean.supertype_id_label,st.id_label);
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
ind_cluster = cl.nCell > min_nCell_cl;

cl_id = cl.id(ind_cluster); 
cl_id_label = cl.id_label(ind_cluster);  cl_freq = cl.freq(ind_cluster,:);


%% Common for Activity score
l=7; ind_AC = 3; ind_c = 4; 
ind_AP = 3; thr_num_cl = 10; thr_num_b = 10; 

thr_num_st = 10; 
IEG_name = ["rPRG_T","rPRG_H","IEG_Kim","rPRG_T_dPRG_T","rPRG_T_rPRG_H",...
    "rPRG_T_rPRG_H_dPRG_T","rPRG_T_rPRG_H_IEG_Kim","rPRG_T_rPRG_H_dPRG_T_IEG_Kim"];

AP_name = {'Anterior','Posterior','All'};

thr_eff_cl = [0 0.25 0.5 0.75 1]; thr_p_val = 0.05; thr_eff_st = 0.5; 
sc_fname = replace(sc_id_label,'/','-');
st_fname = replace(st_id_label,'/','-');

if ind_AP > 2
    ind_cell_AP = 1:size(meta_info,1);
else
    ind_cell_AP = find(meta_roi_AP == ind_AP);
end

temp_meta_info = meta_info(ind_cell_AP,:);
temp_norm_data = norm_data(ind_cell_AP,:);
fpath_AC = ['path/to/supertype_' type_label{n} '_' fname_ref '/' IEG_name{l}];       
[ia,~] = ismember(cl_df_clean.supertype_id,st_id); 
temp_cl_id_all = cl_df_clean.cluster_id(ia); 
temp_cl_id_all = intersect(temp_cl_id_all,cl_id);
temp_cl_id_label_all = cl_df_clean.cluster_id_label(ia); 
temp_cl_id_label_all = intersect(temp_cl_id_label_all,cl_id_label);
[~,ib] = ismember(temp_cl_id_all,cl_id); temp_cl_freq_all = cl_freq(ib,:)';

tmp = readtable('path/to/link_plot_palette.csv');
palette_ref = hex2rgb(table2array(tmp(:,2)));

IEGs = table2cell(readtable(['path/to/' IEG_name{l} '.txt'],'ReadVariableNames',0)); 
IEGs_r = table2array(readtable('Tyssowski_1.txt','ReadVariableNames',0));
IEGs_r_sorted = {'Fos','Fosb','Junb','Nr4a1','Egr1','Egr2','Egr3','Egr4',...
    'Arc','Btg2','Dusp1','Dusp5','Ier2','Gadd45g','Npas4','Amigo3','Klf4','Maff','Ppp1r15a'};
tmp = readtable([fpath '/Materials/Smith_et_al_2019/elife-47889-supp4-v2.csv'],ReadRowNames=true,ReadVariableNames=true);
Gene_NP = table2array(tmp(2:end,1));
tmp = readtable([fpath '/Materials/Smith_et_al_2019/elife-47889-supp5-v2.csv']);
Gene_NPR = table2array(tmp(4:end,1));

%% Behavior reference info
fname = 'path/to/Beh_ref_info_mat_v4.xlsx';
opts = detectImportOptions(fname);
opts = setvartype(opts,{'cluster_id'},'string');
tmp = readtable(fname,opts,'Sheet','Beh_ref_info','ReadVariableNames',1);

ind_row = find(~isnan(table2array(tmp(:,1))));
ref_beh_cl = tmp(ind_row,5:9);
ref_beh_cl.Properties.VariableNames = ["beh_A","beh_B","effect","st","cl"];
ref_beh_cl.beh =join([string(ref_beh_cl.beh_A) string(ref_beh_cl.beh_B)]," vs. ");

for i=1:size(ref_beh_cl,1)
    ref_beh_cl.cl_id{i} = str2double(strsplit(ref_beh_cl.cl{i},','));
end

F1 = cell(num_AC,1);
for h=1:num_AC
    if h<num_AC-1
        F1{h} = zeros(length(thr_eff_cl),8);
    else
        F1{h} = zeros(1,8);    
    end
end

%% MERFISH info
cluster_label = st_id_label;
ref_label = 'CDM_supertype_name';
ROI = {'BST','CEA','MEA',...
    'AVPV','MPO','MPN','AHN','SBPV','SCH','PVH','PVi','VMH','TU','ARH','DMH','PH','PMv',...
    'SI','LPO','LHA','ZI'};

merfish_info = readtable('path/to/meta_merfish.anno.new_ROI.csv');

[ia,~] = ismember(merfish_info.(ref_label),cluster_label); %length(find(ia))
merfish_info = merfish_info(ia,:);

[~,ind_cl] = ismember(merfish_info.(ref_label),cluster_label); 
[~,ind_ROI] = ismember(merfish_info.ROI_group,ROI); 

num_ROI = zeros(length(ROI),length(cluster_label));
prop_ROI = zeros(length(ROI),length(cluster_label));
num_ROI_d = cell(length(ROI),length(cluster_label));
for i=1:length(ROI)
    for j=1:length(cluster_label)
        ind_cell = find(ind_ROI == i & ind_cl == j);        
        num_ROI(i,j) = length(ind_cell);
        num_ROI_d{i,j} = ind_cell;
    end
    prop_ROI(i,:) = num_ROI(i,:)/sum(num_ROI(i,:))*100;
end

num_ROI = num_ROI'; prop_ROI = prop_ROI';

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
