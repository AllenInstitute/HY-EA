% HY_EA_Rev_ED_Fig_8.m
% Percent agreement between the reference labels and published cell-type annotations (printed values only; not a panel of the final manuscript).
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

cl_df = readtable('path/to/WB_taxonomy_HY-EA.xlsx',sheetnames,'cl.df.v9_230722');
cl_df_clean = cl_df(~strcmp(cl_df.class_label,'LQ'),:);

%%
pred_info = readtable('path/to/pred_df.csv');
pred_info.Properties.VariableNames{1} = 'sample_id';
[~,IB] = ismember(pred_info.WB_best_cl,cl_df_clean.cl);
pred_info.WB_best_cl_cl_id_label = cl_df_clean.cluster_id_label(IB);
pred_info.WB_best_cl_st_id_label = cl_df_clean.supertype_id_label(IB);
pred_info.WB_best_cl_sc_id_label = cl_df_clean.subclass_id_label(IB);
pred_info.WB_best_cl_class_id_label = cl_df_clean.class_id_label(IB);
[~,IB] = ismember(pred_info.AIT21_cluster_pred,cl_df_clean.cl);
pred_info.AIT21_supertype_pred = cl_df_clean.supertype_id_label(IB);
pred_info.AIT21_cluster_pred = cl_df_clean.cluster_id_label(IB);
tmp = tabulate(pred_info.batch);
Datasets = tmp(:,1);
[~,IB] = ismember(pred_info.batch,Datasets);

%%
% label1 = 'WB_best_cl_cl_id_label'; label2 = 'AIT21_cluster_pred';
% label1 = 'WB_best_cl_st_id_label'; label2 = 'AIT21_supertype_pred';
% label1 = 'WB_best_cl_sc_id_label'; label2 = 'AIT21_subclass_pred';
label1 = 'WB_best_cl_class_id_label'; label2 = 'AIT21_class_pred';
ind_DOI = 11; 

DOI = Datasets{ind_DOI}; ind_data = find(IB==ind_DOI);
nsample = length(ind_data);
nover = length(find(strcmp(pred_info.(label1)(ind_data),pred_info.(label2)(ind_data))));
disp(nover/nsample*100);

%%
% label1 = 'Author_CellType'; label2 = 'y_pred_HYEA'; ind_DOI = 12; 
% label1 = 'Author_CellType'; label2 = 'y_pred_Liu'; ind_DOI = 5; 
% label1 = 'Author_CellType'; label2 = 'y_pred_Affinati'; ind_DOI = 6; 
% label1 = 'Author_CellType'; label2 = 'y_pred_Welch'; ind_DOI = 9; 
% label1 = 'Author_CellType'; label2 = 'y_pred_Hrvatin'; ind_DOI = 10; 
label1 = 'Author_CellType'; label2 = 'y_pred_Xu'; ind_DOI = 3; 

DOI = Datasets{ind_DOI}; ind_data = find(IB==ind_DOI);
nsample = length(ind_data);
ntype = length(unique(pred_info.(label1)(ind_data)));
nover = length(find(strcmp(pred_info.(label1)(ind_data),pred_info.(label2)(ind_data))));
disp(nover/nsample*100);

%%
meta_info = readtable('path/to/meta_hypoMAP.csv');
meta_info.Properties.VariableNames{1} = 'sample_id';

label1 = 'C465'; label2 = 'y_pred_Hypo';
[IA,IB] = ismember(meta_info.sample_id,pred_info.sample_id); 
ind_meta = find(IA);
ind_data = IB(IA);
nsample = length(ind_data);
ntype = length(unique(meta_info.(label1)(ind_meta)));
nover = length(find(strcmp(meta_info.(label1)(ind_meta),pred_info.(label2)(ind_data))));
disp(nover/nsample*100);


