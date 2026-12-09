% HY_EA_Rev_ED_Fig_17.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% Replaced by Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m, which reads the edgeR results of
% R/final_revision/3_DEG/Step_5_DEG_v2.R instead of the July (Libra) DE tables.
% Extended Data Fig. 14 (DEGs between behavioral conditions): gene filtering (GO terms of mitochondrial, ribosomal and ATP-synthesis genes; sex and QC genes), supertype filtering per behavior and DEG counts.
% It reads the per-contrast DE tables of the July version (Libra); see superseded/README.md.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

%% Gene filtering (pre)
fname = {'GO-0005761.txt','GO-0007005.txt','GO-0033108.txt','GO-0044391.txt',...
    'GO-0098803.txt','GO-0016469.txt','GO-0015986.txt'};
opts = detectImportOptions(['path/to/' fname{1}]); opts.Delimiter = {'MGI:'};
opts.VariableTypes{3} = 'char';

gene_list = char();
for i=1:length(fname)
    tmp = readtable(['path/to/' fname{i}],opts);
    tmp_F = unique(tmp.Var3);
    tmp_ID = [repmat('MGI:',size(tmp_F)) char(tmp_F)];
    gene_list = [gene_list;tmp_ID];
end
gene_list = cellstr(gene_list); gene_list = unique(gene_list);

T = table(gene_list);
writetable(T,'path/to/gene_list_MGI_id.csv');

%% Gene filtering (post)
tmp = readtable('path/to/genes.all.csv','ReadVariableNames',1);
all_genes = table2array(tmp(:,2));
tmp = readtable('path/to/gene_list_info.xlsx','ReadVariableNames',1);
rm_genes = tmp.Symbol;
setdiff(rm_genes,all_genes)
fname = {'genes.mt.csv','genes.qc.csv','genes.sex.csv'};
for i=1:length(fname)
    tmp = readtable(['path/to/' fname{i}],'ReadVariableNames',1);
    rm_genes = [rm_genes;table2array(tmp(:,2))];
end
rm_genes = [rm_genes;{'Atp5a1';'Atp5b';'Atp5h';'Atp5md';'Atp5o'}];
rm_genes = unique(rm_genes);
all_genes_F = setdiff(all_genes,rm_genes);

%% supertype filtering (per Behavior)
cl_id_all = st_id; min_nCell_cl = 20; cl_res = 'supertype'; meta_info.cl_id_label = meta_st_id_label;
ind_beh_pair = [1 1 2 4 6 8 8 9;2 3 3 5 7 9 10 10]; 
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
    writecell(COI{i,2},['path/to/DE_' cl_res '_',...
        num2str(ind_beh_pair(1,i)) '_' num2str(ind_beh_pair(2,i)) '.csv']);    
end

%% DE results  
cluster_label_all = st_id_label; ind_level=2; cl_res = 'supertype';

GOI = {IEGs,Gene_NP,Gene_NPR}; GOI_name = {'IEG','NP','NPR'};

avg_logFC_thr = log2(1.5);

de_type = {'LRT','QLF'}; cl_level = {'sc','st','cl'};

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
    cluster_label = COI{i,2};
    [~,ind_cluster] = ismember(cluster_label,cluster_label_all);

    fname1 = ['path/to/DE_edgeR_' cl_level{ind_level} '_UP_' num2str(ind_beh_pair(1,i)),...
        '_' num2str(ind_beh_pair(2,i)) '_' de_type{1},'.csv'];
    fname2 = ['path/to/DE_edgeR_' cl_level{ind_level} '_DOWN_' num2str(ind_beh_pair(1,i)),...
        '_' num2str(ind_beh_pair(2,i)) '_' de_type{1},'.csv'];

    info_UP = readtable(fname1);
    info_DOWN = readtable(fname2);
    info_UP = info_UP(info_UP.avg_logFC>avg_logFC_thr,:);
    info_DOWN = info_DOWN(info_DOWN.avg_logFC<-avg_logFC_thr,:);

    [ia,~] = ismember(info_UP.gene,all_genes_F);
    info_UP = info_UP(ia,:);
    [ia,~] = ismember(info_DOWN.gene,all_genes_F);
    info_DOWN = info_DOWN(ia,:);

    [~,ind_cl_UP] = ismember(info_UP.cell_type,cluster_label);
    [~,ind_cl_DOWN] = ismember(info_DOWN.cell_type,cluster_label);

    for j=1:length(cluster_label)
        ind_cell_UP = find(ind_cl_UP == j);
        ind_cell_DOWN = find(ind_cl_DOWN == j);

        num.DEG_UP(i,ind_cluster(j)) = length(ind_cell_UP);
        num.DEG_DOWN(i,ind_cluster(j)) = length(ind_cell_DOWN);
        info.DEG_UP{i,ind_cluster(j)} = info_UP(ind_cell_UP,:);
        info.DEG_DOWN{i,ind_cluster(j)} = info_DOWN(ind_cell_DOWN,:);
        
        for m=1:length(GOI)
            [~,ind_UP] = ismember(info_UP.gene,GOI{m});
            [~,ind_DOWN] = ismember(info_DOWN.gene,GOI{m});
    
            GOI_UP = ind_UP(ind_cell_UP);
            GOI_DOWN = ind_DOWN(ind_cell_DOWN);
            ind1 = find(GOI_UP>0); ind2 = find(GOI_DOWN>0);
            info.([GOI_name{m} '_UP']){i,ind_cluster(j)} = info_UP(ind_cell_UP(ind1),:);
            info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)} = info_DOWN(ind_cell_DOWN(ind2),:);
            if ~isempty(ind1)                
                clear temp_GOI;
                gname_UP = info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.gene;
                [~,IB] = ismember(gname_UP,GOI{m});
                temp_GOI(:,1) = -log10(info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.p_val_adj);
                temp_GOI(:,2) = info.([GOI_name{m} '_UP']){i,ind_cluster(j)}.avg_logFC;
                for k=1:length(IB)
                    Stat.(GOI_name{m}){IB(k),i}(:,ind_cluster(j)) = temp_GOI(k,:)';
                end
                num.([GOI_name{m} '_UP'])(i,ind_cluster(j)) = length(ind1);
            end
            if ~isempty(ind2)                
                clear temp_GOI;
                gname_UP = info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.gene;
                [~,IB] = ismember(gname_UP,GOI{m});
                temp_GOI(:,1) = -log10(info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.p_val_adj);
                temp_GOI(:,2) = info.([GOI_name{m} '_DOWN']){i,ind_cluster(j)}.avg_logFC;
                for k=1:length(IB)
                    Stat.(GOI_name{m}){IB(k),i}(:,ind_cluster(j)) = temp_GOI(k,:)';
                end
                num.([GOI_name{m} '_DOWN'])(i,ind_cluster(j)) = length(ind2);
            end
        end
    end
end

%% DE result analysis
ind_beh = [1 2 5:6 8];

tmp_UP = num.DEG_UP(ind_beh,:)-num.IEG_UP(ind_beh,:); tmp_UP = tmp_UP';
tmp_DOWN = num.DEG_DOWN(ind_beh,:)-num.IEG_DOWN(ind_beh,:); tmp_DOWN = tmp_DOWN';
tmp_COI = COI(ind_beh,2);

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

