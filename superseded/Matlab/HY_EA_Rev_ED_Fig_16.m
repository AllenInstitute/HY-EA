% HY_EA_Rev_ED_Fig_16.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% This version adjusted P values with fdr_bh. The final non-neuronal activity-score
% analysis uses Matlab/AS_v2, which uses its own Benjamini-Hochberg function (AS_lib.bh).
% Extended Data Fig. 16 (non-neuronal cells): activity scores, DE, IEG expression, dot plots and heatmaps.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

cl_df = readtable('WMB_Taxonomy_AIT21.xlsx');
cl_df_clean = cl_df(~strcmp(cl_df.class_label,'LQ'),:);
colors.class = readtable('WB_colorpal_HY-EA',sheetnames,'classes');
colors.sc = readtable('WB_colorpal_HY-EA',sheetnames,'subclasses');
colors.st = readtable('WB_colorpal_HY-EA',sheetnames,'supertypes');
colors.cl = readtable('WB_colorpal_HY-EA',sheetnames,'clusters');

meta_info = readtable('path/to/meta_NN_F.HY_EA_AIT21.csv');
% meta_info.Properties.VariableNames{1} = 'sample_id';

meta_sc_id_label = meta_info.HANN_AIT21_subclass_id_label;
meta_st_id_label = meta_info.HANN_AIT21_supertype_id_label;
meta_cl_id_label = meta_info.HANN_AIT21_cluster_id_label;

Behavior = {'Control_M','Attack_M','Sexual_M','Control_F','Sexual_F',...
    'Control_Fear','Fear_strong','Control_Feeding','Fasting','Re-fed_0.5',...
    'Control_Mother','Maternal_Aggression'};

Behavior_disp = {'Control-M','Attack-M','Sexual-M','Control-F','Sexual-F',...
    'Control-Fear','Predator Fear','Control-Feeding','Fasting','Fasting + Re-fed',...
    'Control-Mom','Attack-Mom'};

ind_beh_pair = [1 1 2 4 6 8 8 9 11;2 3 3 5 7 9 10 10 12]; 
Beh_label = cell(1,size(ind_beh_pair,2));
for i=1:size(ind_beh_pair,2)
    Beh_label{i} = [Behavior_disp{ind_beh_pair(1,i)} ' vs ' Behavior_disp{ind_beh_pair(2,i)}];
end
meta_Beh = meta_info.Exp_condition_F;
[~,ib] = ismember(meta_Beh,Behavior);
meta_Beh_disp = Behavior_disp(ib);
meta_info.Beh_disp = meta_Beh_disp';

meta_Beh_d = cell(length(Behavior),1);
for i=1:length(Behavior)
    meta_Beh_d{i} = find(strcmp(meta_Beh,Behavior{i}));
end

roi.levels = {'ROI-1','ROI-2','ROI-3','ROI-4'};
[~,meta_roi_AP] = ismember(meta_info.roi_AP,{'Anterior','Posterior'});
[~,meta_roi_d] = ismember(meta_info.roi_d,roi.levels);

%% Subclass/Supertype/Cluster info
fname_ref = 'SCT_v2';

clear sc st cl; 
tmp = readtable('sc.df.act.NN_HANN.csv','ReadVariableNames',1);
sc.id_label = tmp.subclass_id_label; sc.id = tmp.subclass_id; sc.label = tmp.subclass_label; 
sc.ind = cell(1,length(sc.label)); sc.freq = zeros(length(sc.label),length(Behavior));
for i=1:length(sc.id_label)
    sc.ind{i} = find(strcmp(meta_sc_id_label,sc.id_label{i}));
    sc.nCell(i) = length(sc.ind{i});
    for j=1:length(Behavior)
        sc.freq(i,j) = length(intersect(meta_Beh_d{j},sc.ind{i}));
    end
end

ind_sc = 1:length(sc.label); ind_bad_sc = []; ind_sc = setdiff(ind_sc,ind_bad_sc);
sc_label = sc.label(ind_sc); sc_id = sc.id(ind_sc); 
sc_id_label = sc.id_label(ind_sc);  sc_freq = sc.freq(ind_sc,:);

tmp = readtable('st.df.act.NN_HANN.csv','ReadVariableNames',1);
st.id_label = tmp.supertype_id_label; st.id = tmp.supertype_id; st.label = tmp.supertype_label; 
st.ind = cell(1,length(st.label)); st.freq = zeros(length(st.label),length(Behavior));
for i=1:length(st.id_label)
    st.ind{i} = find(strcmp(meta_st_id_label,st.id_label{i}));
    st.nCell(i) = length(st.ind{i});
    for j=1:length(Behavior)
        st.freq(i,j) = length(intersect(meta_Beh_d{j},st.ind{i}));
    end
end

ind_st = 1:length(st.label); ind_bad_st = []; ind_st = setdiff(ind_st,ind_bad_st);
st_label = st.label(ind_st); st_id = st.id(ind_st); 
st_id_label = st.id_label(ind_st);  st_freq = st.freq(ind_st,:);

min_nCell_cl = 50;
[ia,~] = ismember(cl_df_clean.supertype_id_label,st.id_label);
cl.id = cl_df_clean.cluster_id(ia); cl.id_label = cl_df_clean.cluster_id_label(ia);
cl.fname = cellfun(@(x) strrep(x,'/','-'),cl.id_label,'UniformOutput',false);
cl.freq = zeros(length(cl.id_label),length(Behavior));
[ia,ib] = ismember(meta_cl_id_label,cl.id_label); ind_cl = ib(ia);
for i=1:length(cl.id_label)
    tmp_ind = find(ind_cl == i);    
    for j=1:length(Behavior)
        cl.freq(i,j) = length(intersect(meta_Beh_d{j},tmp_ind));
    end
end

cl.nCell = sum(cl.freq,2);
ind_cluster = cl.nCell > min_nCell_cl;

cl_id = cl.id(ind_cluster); 
cl_id_label = cl.id_label(ind_cluster); cl_freq = cl.freq(ind_cluster,:);

%% Common for Activity score
thr_num_st = 10; thr_num_cl = 3; thr_num_b = 3;
thr_p_val = 0.05; thr_eff_st = 0.75; thr_eff_cl = 0.75;
sc_fname = replace(sc_id_label,'/','-');
st_fname = replace(st_id_label,'/','-');
st_fname_l = replace(st_fname,'_','-');
cl_fname = replace(cl_id_label,'/','-');
cl_fname_l = replace(cl_fname,'_','-');
fname_roi = {'All','ROI-1','ROI-2','ROI-3','ROI-4'}; num_roi = length(fname_roi);

[ia,~] = ismember(cl_df_clean.supertype_id,st_id); 
temp_cl_id_all = cl_df_clean.cluster_id(ia); 
temp_cl_id_all = intersect(temp_cl_id_all,cl_id);

%% Differential activity score analysis (supertype)
tic;
feature_loadings = cell(num_roi,length(st_id_label)); 
cell_embeddings = cell(num_roi,length(st_id_label)); 
sample_id = cell(num_roi,length(st_id_label)); 

p_val_UP = cell(num_roi,1); 
p_val_DOWN = cell(num_roi,1); 
p_val_log_UP = cell(num_roi,1); 
p_val_log_DOWN = cell(num_roi,1); 
p_val_log = cell(num_roi,1); 
eff_size = cell(num_roi,1); 

for i=1:num_roi
    p_val_UP{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_DOWN{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log_UP{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log_DOWN{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log{i} = NaN(length(ind_beh_pair),length(st_id_label));
    eff_size{i} = NaN(length(ind_beh_pair),length(st_id_label));
end

bad_st = [];
for k=1:length(st_id_label)
    for i=1:num_roi    
        fname = ['path/to/' fname_roi{i} '/' st_fname{k} '_AC.csv'];
        fid = fopen(fname);
        if fid ~= -1
            temp_embeddings = readtable(fname,'ReadVariableNames',1);
            sample_id{i,k} = table2array(temp_embeddings(:,1));
            cell_embeddings{i,k} = table2array(temp_embeddings(:,3));
    
            [ia,ib] = ismember(sample_id{i,k},meta_info.sample_id);
            ind_cell_k = ib(ia);
            temp_meta = meta_info(ind_cell_k,:);
            temp_data = cell_embeddings{i,k}(ia);
        
            clear p stats MC* gname; 
            [~,~,stats] = anova1(temp_data,temp_meta.Beh_disp,'off');
            [MC,~,~,gname] = multcompare(stats,'CriticalValueType','lsd','display','off');
            [~,~,~,adj_p] = fdr_bh(MC(:,6)); MC(:,6) = adj_p;
                
            for j=1:length(ind_beh_pair)
                tmp_MC_1 = char(Behavior_disp{ind_beh_pair(1,j)});
                tmp_MC_2 = char(Behavior_disp{ind_beh_pair(2,j)});        
                ind_beh1 = find(strcmp(temp_meta.Exp_condition_F,Behavior{ind_beh_pair(1,j)}));
                ind_beh2 = find(strcmp(temp_meta.Exp_condition_F,Behavior{ind_beh_pair(2,j)}));        
                if ~isempty(find(strcmp(gname,tmp_MC_1),1)) && ~isempty(find(strcmp(gname,tmp_MC_2),1))
                    ind_MC_pre = find(strcmp(gname,tmp_MC_1));
                    ind1 = find(MC(:,1) == ind_MC_pre);
                    ind2 = find(MC(:,2) == ind_MC_pre);
                    ind_pre = union(ind1,ind2);
            
                    ind_MC_post = find(strcmp(gname,tmp_MC_2));
                    ind1 = find(MC(:,1) == ind_MC_post);
                    ind2 = find(MC(:,2) == ind_MC_post);
                    ind_post = union(ind1,ind2);
            
                    tmp_ind_cell = intersect(ind_pre,ind_post);
                    if (MC(tmp_ind_cell,6) < thr_p_val) && length(ind_beh1) > thr_num_b && length(ind_beh2) > thr_num_b    
                        tmp = meanEffectSize(temp_data(ind_beh1),temp_data(ind_beh2),Effect="glass"); 
                        if tmp.Effect < -thr_eff_st
                            p_val_UP{i}(j,k) = MC(tmp_ind_cell,6);
                            p_val_log_UP{i}(j,k) = -log10(MC(tmp_ind_cell,6));
                            p_val_log{i}(j,k) = -log10(MC(tmp_ind_cell,6));
                            eff_size{i}(j,k) = -tmp.Effect;
                        elseif tmp.Effect > thr_eff_st
                            p_val_DOWN{i}(j,k) = MC(tmp_ind_cell,6);
                            p_val_log_DOWN{i}(j,k) = -log10(MC(tmp_ind_cell,6));
                            p_val_log{i}(j,k) = log10(MC(tmp_ind_cell,6));
                            eff_size{i}(j,k) = -tmp.Effect;
                        end
                    end
                end
            end
    end
end
toc;

%% Differential activity score analysis (cluster)
tic;
ind_k = st_id; bad_cl = []; ROI_name = 'All';%All 
[ia,ib] = ismember(ind_k,st_id); k = ib(ia);

p_val_log_cl = cell(num_roi,1); 
eff_size_cl = cell(num_roi,1); 

for i=1:num_roi
    p_val_log_cl{i} = NaN(length(ind_beh_pair),length(cl_id_label));
    eff_size_cl{i} = NaN(length(ind_beh_pair),length(cl_id_label));
end

for h=1:num_roi
    temp_sample_id = []; temp_data_all = [];
    for i=1:length(k)
        temp_sample_id = [temp_sample_id;sample_id{h,k(i)}];
        temp_data_all = [temp_data_all;cell_embeddings{h,k(i)}];    
    end

    [ia,ib] = ismember(temp_sample_id,meta_info.sample_id);
    ind_st = ib(ia);
    temp_meta_st = meta_info(ind_st,:);
    temp_meta_st_Beh = temp_meta_st.Beh_disp;
    temp_meta_st_cl = temp_meta_st.HANN_AIT21_cluster_id_label;
    [~,ind_cl] = ismember(temp_meta_st_cl,cl_id_label);

    [~,ib] = ismember(temp_meta_st.sample_id,temp_sample_id);
    temp_data = temp_data_all(ib,:);

    for i=1:length(cl_id_label)
        ind_cell = find(ind_cl == i);
        tmp_beh = tabulate(temp_meta_st_Beh(ind_cell));
        if (length(ind_cell) > thr_num_cl) && size(tmp_beh,1) > 1 && max(cell2mat(tmp_beh(:,2))) >= thr_num_cl 
            [~,~,stats] = anova1(temp_data(ind_cell),temp_meta_st_Beh(ind_cell),'off');
            [MC,~,~,gname] = multcompare(stats,'CriticalValueType','lsd','display','off');
            [~,~,~,adj_p] = fdr_bh(MC(:,6)); MC(:,6) = adj_p;
                
            for j=1:length(ind_beh_pair)
                tmp_MC_1 = char(Behavior_disp{ind_beh_pair(1,j)});
                tmp_MC_2 = char(Behavior_disp{ind_beh_pair(2,j)});        
                ind_beh1 = find(strcmp(temp_meta_st.Exp_condition_F,Behavior{ind_beh_pair(1,j)}));
                ind_beh2 = find(strcmp(temp_meta_st.Exp_condition_F,Behavior{ind_beh_pair(2,j)}));
                ind_beh1 = intersect(ind_beh1,ind_cell); ind_beh2 = intersect(ind_beh2,ind_cell);
                if ~isempty(find(strcmp(gname,tmp_MC_1),1)) && ~isempty(find(strcmp(gname,tmp_MC_2),1))
                    ind_MC_pre = find(strcmp(gname,tmp_MC_1));
                    ind1 = find(MC(:,1) == ind_MC_pre);
                    ind2 = find(MC(:,2) == ind_MC_pre);
                    ind_pre = union(ind1,ind2);
        
                    ind_MC_post = find(strcmp(gname,tmp_MC_2));
                    ind1 = find(MC(:,1) == ind_MC_post);
                    ind2 = find(MC(:,2) == ind_MC_post);
                    ind_post = union(ind1,ind2);
        
                    tmp_ind_cell = intersect(ind_pre,ind_post);
        
                    if (MC(tmp_ind_cell,6) < thr_p_val) && length(ind_beh1) > thr_num_b && length(ind_beh2) > thr_num_b 
                        tmp = meanEffectSize(temp_data(ind_beh1),temp_data(ind_beh2),Effect="glass");
                        if tmp.Effect < -thr_eff_cl
                            p_val_log_cl{h}(j,i) = -log10(MC(tmp_ind_cell,6));
                            eff_size_cl{h}(j,i) = -tmp.Effect;
                        elseif tmp.Effect > thr_eff_cl
                            p_val_log_cl{h}(j,i) = log10(MC(tmp_ind_cell,6));
                            eff_size_cl{h}(j,i) = -tmp.Effect;
                        end                                            
                    end
                end
            end
        end
    end
end
toc;

%% Dotplots for Activity score (cluster)
bad_cl = []; temp_cl_id = setdiff(cl_id,bad_cl);
ind_beh = [1 2 4:6 8]; clim_max = 4; thr_fdr = 0.05;

tmp = readtable('path/to/plot_palette_act.csv');
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable('path/to/plot_palette_inh.csv');
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_1(end:-1:1);color_ref_2];
ind_cm = hex2rgb(color_ref); 

temp_cl_id = intersect(temp_cl_id,temp_cl_id_all,'stable');
[~,ib] = ismember(temp_cl_id,cl_df_clean.cluster_id); temp_cl_id_label = cl_df_clean.cluster_id_label(ib);
[ind_cl_TF,ind_cl_ref] = ismember(temp_cl_id,temp_cl_id_all);
tmp_eff = NaN(length(ind_beh),length(temp_cl_id)); tmp_fdr = zeros(length(ind_beh),length(temp_cl_id));

for h=2:num_roi
    p_val_log_cl{h}(isnan(p_val_log_cl{h})) = 0;
    tmp_eff(:,ind_cl_TF) = eff_size_cl{h}(ind_beh,ind_cl_ref(ind_cl_TF)); ind_clim = [-clim_max clim_max]; 
    tmp_fdr(:,ind_cl_TF) = sqrt(p_val_log_cl{h}(ind_beh,ind_cl_ref(ind_cl_TF))); thr_fdr_adj = sqrt(-log10(thr_fdr));
    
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
    scatter(Px,Py,Pz,Pc,'filled','MarkerEdgeColor','none');
    y_max = num_beh*y_space;
    ylim([0 y_max]); yticks(1:y_max); xticks(1:num_cl); xlim([0 num_cl]);
    ind_cm = brewermap([],'RdYlBu'); 
    ind_cm = ind_cm(end:-1:1,:); colormap(ind_cm); clim(ind_clim);
    title(['AC-NN: cl for ' fname_roi(h)]);
    
    figure;
    Pz_con = zeros(1,num_beh*num_cl); 
    Pz_con(num_cl+1) = fix(Fscale*2);
    Pz_con(num_cl*2+1) = fix(Fscale*4);
    Pz_con(num_cl*3+1) = fix(Fscale*6);
    Pz_con = Pz_con+Czero;
    scatter(Px,Py,Pz_con,'filled','MarkerEdgeColor','none','MarkerFaceColor','k');
    ylim([0 y_max]); xlim([0 num_cl]);
    title(['AC-NN-Legend for ' fname_roi(h)]);
end

tmp_fdr(isnan(tmp_eff)) = nan;

