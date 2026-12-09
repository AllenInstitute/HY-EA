% HY_EA_Rev_Fig_3_ED_Fig_14_step_2.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% This version adjusted P values with fdr_bh. The final differential activity-score
% analysis is Matlab/AS_v2, which uses its own Benjamini-Hochberg function (AS_lib.bh).
% Figure 3 & Extended Data Fig. 14, step 2: activity-score computation, plots/exports, DE with IEG sets. Requires the step-1 workspace.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

%% Differential activity score analysis (supertype)
GOI = 'Fos'; [~,ind_GOI] = ismember(GOI,genes_data);

tic;
feature_loadings = cell(num_AC,length(st_id_label)); 
% feature_name = cell(num_AC,length(st_id_label)); 
cell_embeddings = cell(num_AC,length(st_id_label)); 
sample_id = cell(1,length(st_id_label)); 

p_val_UP = cell(num_AC,1); 
p_val_DOWN = cell(num_AC,1); 
p_val_log_UP = cell(num_AC,1); 
p_val_log_DOWN = cell(num_AC,1); 
p_val_log = cell(num_AC,1); 
eff_size = cell(num_AC,1); 
Corr_GOI = cell(num_AC,1); 

for i=1:num_AC
    p_val_UP{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_DOWN{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log_UP{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log_DOWN{i} = NaN(length(ind_beh_pair),length(st_id_label));
    p_val_log{i} = NaN(length(ind_beh_pair),length(st_id_label));
    eff_size{i} = NaN(length(ind_beh_pair),length(st_id_label));
    Corr_GOI{i} = zeros(length(st_id_label),2);
end

for k=1:length(st_id_label)
    temp_embeddings = readtable([fpath_AC '/' st_fname{k} '_AC.csv'],'ReadVariableNames',1);
    sample_id{k} = table2array(temp_embeddings(:,1));
    
    for i=1:num_AC
    % for i=ind_AC:ind_AC
        cell_embeddings{i,k} = table2array(temp_embeddings(:,i+1));
    
        [ia,ib] = ismember(sample_id{k},temp_meta_info.sample_id);
        ind_cell_k = ib(ia);
        temp_meta = temp_meta_info(ind_cell_k,:);
        temp_data_GOI = temp_norm_data(ind_cell_k,ind_GOI);
        temp_data = cell_embeddings{i,k}(ia);

        if (i<num_AC-1) && (size(temp_data,1) > thr_num_st) && length(unique(temp_meta.Beh_disp)) > 1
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
        elseif i>=num_AC-1
            for j=1:length(ind_beh_pair)
                ind1 = find(strcmp(temp_meta.Exp_condition_F,Behavior{ind_beh_pair(1,j)}));
                ind2 = find(strcmp(temp_meta.Exp_condition_F,Behavior{ind_beh_pair(2,j)}));
                if ~isempty(ind1) && ~isempty(ind2) && (mean(temp_data(ind1)) > 0 || mean(temp_data(ind2)) > 0)
                    [p,~,~] = ranksum(temp_data(ind1),temp_data(ind2));
                    if p < thr_p_val
                        if mean(temp_data(ind1)) < mean(temp_data(ind2))
                            p_val_UP{i}(j,k) = p;
                            p_val_log_UP{i}(j,k) = -log10(p);
                            p_val_log{i}(j,k) = -log10(p);
                        else
                            p_val_DOWN{i}(j,k) = p;
                            p_val_log_DOWN{i}(j,k) = -log10(p);
                            p_val_log{i}(j,k) = log10(p);
                        end
                    end
                end
            end
        end
    end
end

fname = ['path/to/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
save(fname,"cell_embeddings","sample_id","p_val_UP","p_val_DOWN",...
    "p_val_log_UP","p_val_log_DOWN","p_val_log","eff_size");
toc;

%% Differential activity score analysis (cluster)
tic;
fname = ['path/to/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);

ind_k = st_id; bad_cl = []; ROI_name = 'All';%All 
[ia,ib] = ismember(ind_k,st_id); k = ib(ia);

p_val_log_cl_raw = cell(num_AC,1);
p_val_log_cl = cell(num_AC,length(thr_eff_cl));
eff_size_cl = cell(num_AC,length(thr_eff_cl));
temp_sample_id = [];
for i=1:length(k)
    temp_sample_id = [temp_sample_id;sample_id{k(i)}];
end

[ia,ib] = ismember(temp_sample_id,temp_meta_info.sample_id);
ind_st = ib(ia);
temp_meta_st = temp_meta_info(ind_st,:);
temp_meta_st_Beh = temp_meta_st.Beh_disp;
temp_meta_st_cl = temp_meta_st.([type_label{n} '_AIT21_cluster_id_label']);
[~,ind_cl] = ismember(temp_meta_st_cl,temp_cl_id_label_all);

for h=1:num_AC
% for h=ind_AC:ind_AC
    temp_data_all = [];
    for i=1:length(k)
        temp_data_all = [temp_data_all;cell_embeddings{h,k(i)}];    
    end
    [~,ib] = ismember(temp_meta_st.sample_id,temp_sample_id);
    temp_data = temp_data_all(ib,:);

    for i=1:length(thr_eff_cl)
        p_val_log_cl{h,i} = NaN(length(ind_beh_pair),length(temp_cl_id_label_all));
        eff_size_cl{h,i} = NaN(length(ind_beh_pair),length(temp_cl_id_label_all));
    end
    for i=1:length(temp_cl_id_label_all)
        ind_cell = find(ind_cl == i);
        tmp_beh = tabulate(temp_meta_st_Beh(ind_cell));
        if (length(ind_cell) > thr_num_cl) && size(tmp_beh,1) > 1 && max(cell2mat(tmp_beh(:,2))) >= thr_num_cl 
            if h<num_AC-1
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
                        p_val_log_cl_raw{h}(j,i) = -log10(MC(tmp_ind_cell,6));
        
                        if (MC(tmp_ind_cell,6) < thr_p_val) && length(ind_beh1) > thr_num_b && length(ind_beh2) > thr_num_b 
                            tmp = meanEffectSize(temp_data(ind_beh1),temp_data(ind_beh2),Effect="glass");
                            for m=1:length(thr_eff_cl)
                                if tmp.Effect < -thr_eff_cl(m)
                                    p_val_log_cl{h,m}(j,i) = -log10(MC(tmp_ind_cell,6));
                                    eff_size_cl{h,m}(j,i) = -tmp.Effect;
                                elseif tmp.Effect > thr_eff_cl(m)
                                    p_val_log_cl{h,m}(j,i) = log10(MC(tmp_ind_cell,6));
                                    eff_size_cl{h,m}(j,i) = -tmp.Effect;                                    
                                end                    
                            end
                        end
                    end
                end
            elseif h>=num_AC-1                
                for j=1:length(ind_beh_pair)
                    ind1 = find(strcmp(temp_meta_st.Exp_condition_F,Behavior{ind_beh_pair(1,j)}));
                    ind2 = find(strcmp(temp_meta_st.Exp_condition_F,Behavior{ind_beh_pair(2,j)}));
                    ind1 = intersect(ind_cell,ind1); ind2 = intersect(ind_cell,ind2);
                    if ~isempty(ind1) && ~isempty(ind2) && (mean(temp_data(ind1)) > 0 || mean(temp_data(ind2)) > 0)
                        [p,~,~] = ranksum(temp_data(ind1),temp_data(ind2));
                        if p < thr_p_val                    
                            if mean(temp_data(ind1)) < mean(temp_data(ind2))
                                p_val_log_cl{h,1}(j,i) = -log10(p);
                            else
                                p_val_log_cl{h,1}(j,i) = log10(p);
                            end
                        end
                    end
                end
            end
        end
    end
end

fname = ['path/to/AC_results_cl_' fname_ref '_' AP_name{ind_AP} '.mat'];
save(fname,"p_val_log_cl_raw","p_val_log_cl","eff_size_cl");
toc;

%% Compapre F1 scores (ED Fig.13B in cluster) w/ ref_beh_cl
num_beh_all = cell(6,1);
for l=1:8
    % l=8;
    fpath_AC = ['path/to/supertype_',type_label{n} '_' fname_ref '/' IEG_name{l}];       

    fname = [fpath_AC '/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
    load(fname);
    fname = [fpath_AC '/AC_results_cl_' fname_ref '_' AP_name{ind_AP} '.mat'];
    load(fname);
    
    [~,ind_beh] = ismember(ref_beh_cl.beh,Behavior_disp_all);
    
    for h=1:4        
        for j=1:length(thr_eff_cl)
            num_beh = array2table(zeros([size(ref_beh_cl,1) 4]));
            num_beh.Properties.VariableNames = ["TP","TN","FP","FN"];
            for i=1:size(ref_beh_cl,1)
                if ~isnan(ref_beh_cl.cl_id{i})
                    [~,ind_cl] = ismember(ref_beh_cl.cl_id{i},temp_cl_id_all);
                    temp_eff = eff_size_cl{h,j}(ind_beh(i),ind_cl); 
                else
                    [~,ind_cl] = ismember(ref_beh_cl.st{i},st_id_label);
                    temp_eff = eff_size{h,1}(ind_beh(i),ind_cl);
                end
    
                if ref_beh_cl.effect(i) == 1 
                    if sum(temp_eff > 0)
                        num_beh.TP(i) = 1;
                    else
                        num_beh.FN(i) = 1;
                    end
                else
                    if sum(temp_eff > 0) || sum(temp_eff < 0)
                        num_beh.FP(i) = 1;
                    else
                        num_beh.TN(i) = 1;
                    end
                end
            end
            precision = sum(num_beh.TP)/(sum(num_beh.TP) + sum(num_beh.FP));
            recall = sum(num_beh.TP)/(sum(num_beh.TP) + sum(num_beh.FN));
            F1{h}(j,l) = 2*precision*recall/(precision+recall);
            num_beh_all{h}{j,l} = num_beh;
        end
    end
    
    for h=5:6        
        num_beh = array2table(zeros([size(ref_beh_cl,1) 4]));
        num_beh.Properties.VariableNames = ["TP","TN","FP","FN"];
        for i=1:size(ref_beh_cl,1)
            if ~isnan(ref_beh_cl.cl_id{i})
                [~,ind_cl] = ismember(ref_beh_cl.cl_id{i},temp_cl_id_all);
                temp_p_val = p_val_log_cl{h,1}(ind_beh(i),ind_cl);
            else
                [~,ind_cl] = ismember(ref_beh_cl.st{i},st_id_label);
                temp_p_val = p_val_log{h,1}(ind_beh(i),ind_cl);
            end
    
            if ref_beh_cl.effect(i) == 1
                if sum(~isnan(temp_p_val))
                    num_beh.TP(i) = 1;
                else
                    num_beh.FN(i) = 1;
                end
            else
                if sum(~isnan(temp_p_val))
                    num_beh.FP(i) = 1;
                else
                    num_beh.TN(i) = 1;
                end
            end
        end
        precision = sum(num_beh.TP)/(sum(num_beh.TP) + sum(num_beh.FP));
        recall = sum(num_beh.TP)/(sum(num_beh.TP) + sum(num_beh.FN));
        F1{h}(1,l) = 2*precision*recall/(precision+recall);
        num_beh_all{h}{l} = num_beh;
    end    
end

%% DE Analysis w/ adjusted IEG sets (ED Fig.13C-D)
l=7;
fpath_AC = ['path/to/supertype_' type_label{n} '_' fname_ref '/' IEG_name{l}];       

fname = [fpath_AC '/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);
fname = [fpath_AC '/AC_results_cl_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);

% for supertype
% cluster_label = st_id_label; m=2;
% eff_size_all = eff_size{ind_AC,1}; p_val_all = p_val_log{ind_AC,1};
% thr_eff = thr_eff_st;

% for cluster
cluster_label = temp_cl_id_label_all; m=3;
eff_size_all = eff_size_cl{ind_AC,ind_c}; p_val_all = p_val_log_cl{ind_AC,ind_c};
thr_eff = thr_eff_cl(ind_c);

avg_logFC_thr = log2(2);
de_type = {'LRT','QLF'}; cl_level = {'sc','st','cl'};

ind_beh_pair = [1 1 4 6 8 9;2 3 5 7 9 10]; ind_beh = [1:2 4:6 8];

num.IEG_UP = zeros(size(ind_beh_pair,2),length(cluster_label));
num.IEG_DOWN = zeros(size(ind_beh_pair,2),length(cluster_label));
Prop.IEG_UP = zeros(size(ind_beh_pair,2),length(cluster_label));
Prop.IEG_DOWN = zeros(size(ind_beh_pair,2),length(cluster_label));

for j=1:size(ind_beh_pair,2)
    fname1 = ['path/to/DE_edgeR_' cl_level{m} '_UP_' num2str(ind_beh_pair(1,j)),...
        '_' num2str(ind_beh_pair(2,j)) '_' de_type{1},'.csv'];
    fname2 = ['path/to/DE_edgeR_' cl_level{m} '_DOWN_' num2str(ind_beh_pair(1,j)),...
        '_' num2str(ind_beh_pair(2,j)) '_' de_type{1},'.csv'];

    info_UP = readtable(fname1);
    info_DOWN = readtable(fname2);
    info_UP = info_UP(info_UP.avg_logFC>avg_logFC_thr,:);
    info_DOWN = info_DOWN(info_DOWN.avg_logFC<-avg_logFC_thr,:);

    [~,ind_cl_UP] = ismember(info_UP.cell_type,cluster_label);
    [~,ind_cl_DOWN] = ismember(info_DOWN.cell_type,cluster_label);

    for k=1:length(cluster_label)
        ind_cell_UP = find(ind_cl_UP == k);
        ind_cell_DOWN = find(ind_cl_DOWN == k);

        [~,ind_IEG_UP] = ismember(info_UP.gene,IEGs);
        [~,ind_IEG_DOWN] = ismember(info_DOWN.gene,IEGs);    
    
        IEG_UP = ind_IEG_UP(ind_cell_UP);
        IEG_DOWN = ind_IEG_DOWN(ind_cell_DOWN);        
    
        ind1 = find(IEG_UP>0); ind2 = find(IEG_DOWN>0);
        num.IEG_UP(j,k) = length(ind1);
        num.IEG_DOWN(j,k) = length(ind2);
        Prop.IEG_UP(j,k) = num.IEG_UP(j,k)/length(IEGs)*100;
        Prop.IEG_DOWN(j,k) = num.IEG_DOWN(j,k)/length(IEGs)*100;
    end
end
tmp_ind = 1:length(cluster_label);
tmp_UP = num.IEG_UP(:,tmp_ind)'; tmp_DOWN = -num.IEG_DOWN(:,tmp_ind)';
tmp_UP_prop = Prop.IEG_UP(:,tmp_ind)'; 
tmp_eff_size = eff_size_all(ind_beh,tmp_ind)'; tmp_p_val_log = p_val_all(ind_beh,tmp_ind)';

ind1 = find(tmp_eff_size>thr_eff); ind2 = setdiff(1:(size(tmp_eff_size,1)*size(tmp_eff_size,2)),ind1);
x1 = tmp_UP(ind1); xx1 = tmp_UP(ind2)';

x_beh = cell(size(tmp_eff_size,2),2); x_beh_prob = cell(size(tmp_eff_size,2),2);
for i=1:size(tmp_eff_size,2)
    ind1 = find(tmp_eff_size(:,i)>thr_eff);
    ind2 = setdiff(1:size(tmp_eff_size,1),ind1);
    x_beh{i,1} = tmp_UP(ind1,i);
    x_beh{i,2} = tmp_UP(ind2,i);
    x_beh_prob{i,1} = tmp_UP_prop(tmp_eff_size(:,i)>thr_eff,i);
    x_beh_prob{i,2} = tmp_UP_prop(isnan(tmp_p_val_log(:,i)),i);
end
