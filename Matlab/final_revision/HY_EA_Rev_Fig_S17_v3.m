% HY_EA_Rev_Fig_S17_v3.m
% Final revision, Extended Data Fig. 14: gene filtering (GO terms of mitochondrial, ribosomal and
% ATP-synthesis genes; sex and QC genes), cluster filtering per behavior, and counts of DEGs between
% behavioral conditions from the edgeR results of R/final_revision/3_DEG/Step_5_DEG_v2.R
% (fold change > 1.5). Needs the workspace of HY_EA_submission_4_pre_v2.m.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% Gene filtering (pre)
fname_GOI = {'GO-0005761.txt','GO-0007005.txt','GO-0033108.txt','GO-0044391.txt',...
    'GO-0098803.txt','GO-0016469.txt','GO-0015986.txt'};
opts = detectImportOptions([fpath '/Figures/scratch/Fig_S17/gene_list/' fname_GOI{1}]); opts.Delimiter = {'MGI:'};
opts.VariableTypes{3} = 'char';
% gene_list = cell();
gene_list = char();
for i=1:length(fname_GOI)
    tmp = readtable([fpath '/Figures/scratch/Fig_S17/gene_list/' fname_GOI{i}],opts);
    tmp_F = unique(tmp.Var3);
    tmp_ID = [repmat('MGI:',size(tmp_F)) char(tmp_F)];
    gene_list = [gene_list;tmp_ID];
end
gene_list = cellstr(gene_list); gene_list = unique(gene_list);

T = table(gene_list);
writetable(T,[fpath '/Figures/scratch/Fig_S17/gene_list/gene_list_MGI_id.csv']);

%% Gene filtering (post)
tmp = readtable([fpath '/Figures/scratch/Fig_S17/gene_list/genes.all.csv'],'ReadVariableNames',1);
all_genes = table2array(tmp(:,2));
tmp = readtable([fpath '/Figures/scratch/Fig_S17/gene_list/gene_list_info.xlsx'],'ReadVariableNames',1);
rm_genes = tmp.Symbol;
setdiff(rm_genes,all_genes)
% fname_gene = {'genes.IEGs.csv','genes.mt.csv','genes.qc.csv','genes.sex.csv'};
fname_gene = {'genes.mt.csv','genes.qc.csv','genes.sex.csv'};
for i=1:length(fname_gene)
    tmp = readtable([fpath '/Figures/scratch/Fig_S17/gene_list/' fname_gene{i}],'ReadVariableNames',1);
    rm_genes = [rm_genes;table2array(tmp(:,2))];
end
rm_genes = [rm_genes;{'Atp5a1';'Atp5b';'Atp5h';'Atp5md';'Atp5o'}];
rm_genes = unique(rm_genes);
all_genes_F = setdiff(all_genes,rm_genes);

%% Cluster filtering (per Behavior)
% cl_id_all = cl_act.id; min_nCell_cl = 10; cl_res = 'cluster'; meta_info.cl_id_label = meta_cl_id_label;
cl_id_all = st_act.id; min_nCell_cl = 20; cl_res = 'supertype'; meta_info.cl_id_label = meta_st_id_label;
ind_beh_pair = [1 1 2 4 6 8 8 9 11;2 3 3 5 7 9 10 10 12]; 
[~,ib] = ismember(meta_info.cl_id_label,cl_df_clean.([cl_res '_id_label']));
meta_info.cl_id = cl_df_clean.([cl_res '_id'])(ib);
COI = cell(size(ind_beh_pair,2),2); ind_cell = cell(2,1);
for i=1:size(ind_beh_pair,2)
    ind_cell{1} = meta_Beh_d{ind_beh_pair(1,i)};
    ind_cell{2} = meta_Beh_d{ind_beh_pair(2,i)};
    bad_cl_id = []; tmp_cl_id = cell(2,1);
    for j=1:2
        tmp_cl_id{j} = unique(meta_info.cl_id(ind_cell{j}));
        cl_info = tabulate(meta_info.cl_id_label(ind_cell{j}));        
        num_cl = cell2mat(cl_info(:,2));
        tmp_cl = cl_info(num_cl<=min_nCell_cl,1);
        [~,ib] = ismember(tmp_cl,cl_df_clean.([cl_res '_id_label']));
        bad_cl_id = [bad_cl_id;cl_df_clean.([cl_res '_id'])(ib)];
    end
    tmp_cl_id_all = unique(intersect(tmp_cl_id{1},tmp_cl_id{2}));
    COI{i,1} = setdiff(intersect(cl_id_all,tmp_cl_id_all),unique(bad_cl_id));
    [~,ib] = ismember(COI{i,1},cl_df_clean.([cl_res '_id']));
    COI{i,2} = cl_df_clean.([cl_res '_id_label'])(ib);
    writecell(COI{i,2},[fpath '/Figures/scratch/Fig_S17/cell_type_info/DE_' cl_res '_',...
        num2str(ind_beh_pair(1,i)) '_' num2str(ind_beh_pair(2,i)) '.csv']);    
end

%% DE results  
cluster_label_all = cl_act.id_label; ind_level=3; cl_res = 'cluster';
% cluster_label_all = st_act.id_label; ind_level=2; cl_res = 'supertype';

GOI = {IEGs,Gene_NP,Gene_NPR}; GOI_name = {'IEG','NP','NPR'};

avg_logFC_thr = log2(1.5);
% avg_logFC_thr = log2(2);

de_type = {'LRT','QLF'}; cl_level = {'sc','st','cl'};

info_DEG_all = readtable([fpath '/Analysis/DEG/' fname_post '/pseudobulk_edgeR_',...
    cl_level{ind_level} '_' de_type{1} '_summary.csv']);
temp_cl_label = unique(info_DEG_all.cell_type);
cluster_label_all = intersect(cluster_label_all,temp_cl_label);
bad_cl = setdiff(temp_cl_label,cluster_label_all);
[ind_bad,~] = ismember(info_DEG_all.cell_type,bad_cl);
info_DEG_all = info_DEG_all(ind_bad == 0,:);

[ia,ind_BOI_all] = ismember(info_DEG_all.contrast,Beh_label); length(find(ia == 0))

tmp = readtable([fpath '/Analysis/DEG/' fname_post '/pseudobulk_edgeR_',...
    cl_level{ind_level} '_' de_type{1} '_sig.csv']);
info_UP_all = tmp(tmp.log2FC>0,:); info_DOWN_all = tmp(tmp.log2FC<0,:);

[ia,ind_BOI_UP] = ismember(info_UP_all.contrast,Beh_label); length(find(ia == 0))
[ia,ind_BOI_DOWN] = ismember(info_DOWN_all.contrast,Beh_label); length(find(ia == 0))

clear Stat num info;
for m=1:length(GOI)
    Stat.(GOI_name{m}) = cell(length(IEGs),size(ind_beh_pair,2));
    for i=1:size(ind_beh_pair,2)
        for k=1:length(GOI{m})
            Stat.(GOI_name{m}){k,i} = zeros(2,length(cluster_label_all));
            Stat.(GOI_name{m}){k,i}(2,:) = nan(1,length(cluster_label_all));
        end
    end
    num.([GOI_name{m} '_UP']) = zeros(size(ind_beh_pair,2),length(cluster_label_all));
    num.([GOI_name{m} '_DOWN']) = zeros(size(ind_beh_pair,2),length(cluster_label_all));
    info.([GOI_name{m} '_UP']) = cell(size(ind_beh_pair,2),length(cluster_label_all));
    info.([GOI_name{m} '_DOWN']) = cell(size(ind_beh_pair,2),length(cluster_label_all));
end

num.DEG_UP = zeros(size(ind_beh_pair,2),length(cluster_label_all));
num.DEG_DOWN = zeros(size(ind_beh_pair,2),length(cluster_label_all));
info.DEG_UP = cell(size(ind_beh_pair,2),length(cluster_label_all));
info.DEG_DOWN = cell(size(ind_beh_pair,2),length(cluster_label_all));

for i=1:size(ind_beh_pair,2)
    ind_BOI = find(ind_BOI_all == i);
    info_DEG = info_DEG_all(ind_BOI,:);
    cluster_label = info_DEG.cell_type;
    [~,ind_cluster] = ismember(cluster_label,cluster_label_all);

    num.DEG_UP(i,ind_cluster) = info_DEG.n_up;
    num.DEG_DOWN(i,ind_cluster) = info_DEG.n_down;
    
    info_UP = info_UP_all(ind_BOI_UP == i,:);
    info_DOWN = info_DOWN_all(ind_BOI_DOWN == i,:);

    [~,ind_cl_UP] = ismember(info_UP.cell_type,cluster_label);
    [~,ind_cl_DOWN] = ismember(info_DOWN.cell_type,cluster_label);

    for j=1:length(cluster_label)
        ind_cell_UP = find(ind_cl_UP == j);
        ind_cell_DOWN = find(ind_cl_DOWN == j);

        for m=1:length(GOI)
            [~,ind_gene_UP] = ismember(info_UP.gene,GOI{m});
            [~,ind_gene_DOWN] = ismember(info_DOWN.gene,GOI{m});

            GOI_UP = ind_gene_UP(ind_cell_UP);
            GOI_DOWN = ind_gene_DOWN(ind_cell_DOWN);
            ind1 = find(GOI_UP>0); ind2 = find(GOI_DOWN>0);
            info.([GOI_name{m} '_UP']){i,ind_cluster(j)} = info_UP(ind_cell_UP(ind1),:);
            info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)} = info_DOWN(ind_cell_DOWN(ind2),:);
            if ~isempty(ind1)                
                clear temp_GOI;
                gname_UP = info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.gene;
                [~,IB] = ismember(gname_UP,GOI{m});
                temp_GOI(:,1) = -log10(info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.FDR);
                temp_GOI(:,2) = info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.log2FC;
                for k=1:length(IB)
                    Stat.(GOI_name{m}){IB(k),i}(:,ind_cluster(j)) = temp_GOI(k,:)';
                end
                num.([GOI_name{m} '_UP'])(i,ind_cluster(j)) = length(ind1);
            end
            if ~isempty(ind2)                
                clear temp_GOI;
                gname_UP = info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.gene;
                [~,IB] = ismember(gname_UP,GOI{m});
                temp_GOI(:,1) = -log10(info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.FDR);
                temp_GOI(:,2) = info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.log2FC;
                for k=1:length(IB)
                    Stat.(GOI_name{m}){IB(k),i}(:,ind_cluster(j)) = temp_GOI(k,:)';
                end
                num.([GOI_name{m} '_DOWN'])(i,ind_cluster(j)) = length(ind2);
            end
        end
    end
end

ind_beh = [1 2 5 6 8];
tmp_up = num.DEG_UP(ind_beh,:)-num.IEG_UP(ind_beh,:); tmp_up = tmp_up';
tmp_down = num.DEG_DOWN(ind_beh,:)-num.IEG_DOWN(ind_beh,:); tmp_down = tmp_down';

max(tmp_up,[],1)
max(tmp_down,[],1)

DE_cl_id_label = cluster_label_all;
% st_id_label = cluster_label_all;
% [~,ib] = ismember(st_id_label,cl_df_clean.supertype_id_label); st_id = cl_df_clean.supertype_id(ib); 

save([fpath '/Analysis/DEG/' fname_post '/Stat_' cl_res '.mat'],"Stat","num","DE_cl_id_label");

%% DE result analysis
ind_beh = [1 2 5:6 8];

tmp_UP = num.DEG_UP(ind_beh,:)-num.IEG_UP(ind_beh,:); tmp_UP = tmp_UP';
tmp_DOWN = num.DEG_DOWN(ind_beh,:)-num.IEG_DOWN(ind_beh,:); tmp_DOWN = tmp_DOWN';
tmp_COI = COI(ind_beh,2);

% for i=1:size(tmp_COI,1)
%     [ia,~] = ismember(cluster_label_all,tmp_COI{i});
%     % tmp_UP(~ia,i) = -1; tmp_DOWN(~ia,i) = -1;
%     tmp_UP(~ia,i) = nan; tmp_DOWN(~ia,i) = nan;
% end

prctile(num.DEG_UP(ind_beh,:),90,2)
prctile(num.DEG_DOWN(ind_beh,:),90,2)
prctile(num.DEG_UP(ind_beh,:)-num.IEG_UP(ind_beh,:),90,2)
prctile(num.DEG_DOWN(ind_beh,:)-num.IEG_DOWN(ind_beh,:),90,2)

prctile(num.NP_UP(ind_beh,:),99,2)
prctile(num.NP_DOWN(ind_beh,:),99,2)
prctile(num.NPR_UP(ind_beh,:),99,2)
prctile(num.NPR_DOWN(ind_beh,:),99,2)

%% plot subclass color labels
COI_colors_st = hex2rgb(colors.st.supertype_color(st_id));
figure; image(uint8(255*cat(3,COI_colors_st(:,1)',COI_colors_st(:,2)',COI_colors_st(:,3)'))); axis off;

[~,ib] = ismember(st_id,cl_df_clean.supertype_id); ind_sc = cl_df_clean.subclass_id(ib); 
[~,ib] = ismember(ind_sc,colors.sc.subclass_id); COI_colors_sc = hex2rgb(colors.sc.subclass_color(ib));
figure; image(uint8(255*cat(3,COI_colors_sc(:,1)',COI_colors_sc(:,2)',COI_colors_sc(:,3)'))); axis off;

%% DE results (sex)
genes.M = {'Ddx3y', 'Eif2s3y', 'Uty', 'Kdm5d', 'Gm29650'};
genes.F = {'Xist', 'Tsix'};

fpath_DE_sex = 'path/to/2023_HY-EA/submission_2/Tables/S10/';
tmp = readtable([fpath_DE_sex 'DE_sex_ref_edgeR_st_F.csv'],'ReadVariableNames',1);
tmp = tmp(abs(tmp.avg_logFC)>log2(1.5),:);
[ia,~] = ismember(tmp.gene,genes.F);
sDEG_info.F = tmp(~ia,{'cell_type','gene','avg_logFC','p_val','p_val_adj'});
tmp = readtable([fpath_DE_sex 'DE_sex_ref_edgeR_st_M.csv'],'ReadVariableNames',1);
tmp = tmp(abs(tmp.avg_logFC)>log2(1.5),:);
[ia,~] = ismember(tmp.gene,genes.M);
sDEG_info.M = tmp(~ia,{'cell_type','gene','avg_logFC','p_val','p_val_adj'});

[~,ind_F] = ismember(sDEG_info.F.cell_type,st_id_label);
[~,ind_M] = ismember(sDEG_info.M.cell_type,st_id_label);
num_sex = zeros(length(st_id_label),2);
for i=1:length(st_id_label)
    num_sex(i,1) = length(find(ind_F==i));
    num_sex(i,2) = length(find(ind_M==i));
end
