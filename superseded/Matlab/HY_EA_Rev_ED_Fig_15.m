% HY_EA_Rev_ED_Fig_15.m
% SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
% It plots the fdr_bh-based results of HY_EA_Rev_Fig_3_ED_Fig_14_step_2.m (also superseded),
% and its figure (maternal behavior) is not in the final manuscript.
% Extended Data Fig. 15: activity-score dot plots (supertype and cluster).
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to
% your local paths. Scripts are section-based / run interactively and share a
% workspace; see README for the recommended run order.

l=7; ind_AP = 3;
fpath_AC = ['path/to/supertype_',type_label{n} '_' fname_ref '/' IEG_name{l}];       

fname = [fpath_AC '/AC_results_st_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);
fname = [fpath_AC '/AC_results_cl_' fname_ref '_' AP_name{ind_AP} '.mat'];
load(fname);

%% Dotplots for Activity score (supertype)
ind_beh = [1 9]; clim_max = 4; thr_st_freq = 20;
bad_st = union(find(st_freq(:,11)<thr_st_freq),find(st_freq(:,12)<thr_st_freq)); 
ind_st = 1:length(st_id_label); ind_st = setdiff(ind_st,bad_st);

tmp = readtable('path/to/plot_palette_act.csv');
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable('path/to/plot_palette_inh.csv');
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_1(end:-1:1);color_ref_2];
ind_cm = hex2rgb(color_ref); 

tmp_eff_st = eff_size{ind_AC}(ind_beh,ind_st); ind_clim = [-clim_max clim_max]; 
% COI_st = st_id_label(ind_st(~isnan(tmp_eff_st))); COI_st_freq = st_freq(ind_st(~isnan(tmp_eff_st)),11:12);
tmp_fdr_st = p_val_log{ind_AC}(ind_beh,ind_st); tmp_fdr = zeros(length(ind_beh),length(ind_st)); 
tmp_fdr(~isnan(tmp_fdr_st)) = sqrt(abs(tmp_fdr_st(~isnan(tmp_fdr_st))));

num_beh = 2*length(ind_beh); num_cl = length(ind_st);
tmp_eff_adj = NaN(num_beh,num_cl); tmp_fdr_adj = zeros(num_beh,num_cl);
for i=1:length(ind_beh)
    ind_pos = find(tmp_eff_st(i,:)>0); ind_neg = find(tmp_eff_st(i,:)<0);
    tmp_eff_adj((i-1)*2+1,ind_pos) = tmp_eff_st(i,ind_pos); 
    tmp_eff_adj(i*2,ind_neg) = tmp_eff_st(i,ind_neg);
    tmp_fdr_adj((i-1)*2+1,ind_pos) = tmp_fdr(i,ind_pos); 
    tmp_fdr_adj(i*2,ind_neg) = tmp_fdr(i,ind_neg);
end
Czero = 0.01; Fscale = 50; y_space = 2;

Px = zeros(1,num_beh*num_cl); 
Py = zeros(1,num_beh*num_cl); 
Pz = zeros(1,num_beh*num_cl);
Pc = zeros(1,num_beh*num_cl);
count = 0;
for i=1:num_beh
    Px(count+1:count+num_cl) = 1:num_cl;
    Py(count+1:count+num_cl) = num_beh-i+1;
    Pz(count+1:count+num_cl) = fix(Fscale*tmp_fdr_adj(i,:))+Czero;
    Pc(count+1:count+num_cl) = tmp_eff_adj(i,:);
    count = count + num_cl;
end

figure; grid on;
scatter(Px,Py,Pz,Pc,'filled','MarkerEdgeColor','none');
y_max = num_beh*y_space;
ylim([0 y_max]); yticks(1:y_max); xticks(1:num_cl); xlim([0 num_cl]);
ind_cm = brewermap([],'RdYlBu'); 
ind_cm = ind_cm(end:-1:1,:); colormap(ind_cm); clim(ind_clim);
xticklabels(st_id(ind_st));

num_row = 4;
Px = zeros(1,num_row*num_cl); 
Py = zeros(1,num_row*num_cl); 
count = 0;
for i=1:num_row
    Px(count+1:count+num_cl) = 1:num_cl;
    Py(count+1:count+num_cl) = num_row-i+1;
    count = count + num_cl;
end
figure;
Pz_con = zeros(1,num_row*num_cl); 
Pz_con(num_cl+1) = fix(Fscale*1.5);
Pz_con(num_cl*2+1) = fix(Fscale*3);
Pz_con(num_cl*3+1) = fix(Fscale*4.5);
Pz_con = Pz_con+Czero;
scatter(Px,Py,Pz_con,'filled','MarkerEdgeColor','none','MarkerFaceColor','k');
ylim([0 y_max]); xlim([0 num_cl]);

%% plot subclass color labels
COI = st_id(ind_st);
[~,ib] = ismember(COI,cl_df_clean.supertype_id);
ind_sc = cl_df_clean.subclass_id(ib); 
[~,ib] = ismember(ind_sc,colors.sc.subclass_id); COI_colors_sc = hex2rgb(colors.sc.subclass_color(ib));

figure; image(uint8(255*cat(3,COI_colors_sc(:,1)',COI_colors_sc(:,2)',COI_colors_sc(:,3)'))); grid off;

%% Dotplots for Activity score (cluster)
ind_beh = 9; clim_max = 4; thr_fdr = 0.05;
% temp_cl_id = [1290 1297 1306 1227 1231]; %Fig_1
tmp_eff_all = eff_size_cl{ind_AC,ind_c}(ind_beh,:); ind_cl = find(~isnan(tmp_eff_all)); 
COI = temp_cl_id_label_all(ind_cl); temp_cl_id = temp_cl_id_all(ind_cl);
COI_freq = temp_cl_freq_all(11:12,ind_cl)';

tmp = readtable('path/to/plot_palette_act.csv');
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable('path/to/plot_palette_inh.csv');
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_1(end:-1:1);color_ref_2];
ind_cm = hex2rgb(color_ref); 

temp_cl_id = intersect(temp_cl_id,temp_cl_id_all,'stable');
[ind_cl_TF,ind_cl_ref] = ismember(temp_cl_id,temp_cl_id_all);
tmp_eff = NaN(length(ind_beh),length(temp_cl_id)); tmp_fdr = zeros(length(ind_beh),length(temp_cl_id));

tmp_eff(:,ind_cl_TF) = tmp_eff_all(:,ind_cl_ref(ind_cl_TF)); ind_clim = [-clim_max clim_max]; 
% tmp_fdr(:,ind_cl_TF) = p_val_log_cl_raw{ind_AC}(ind_beh,ind_cl_ref(ind_cl_TF)); thr_fdr_adj = -log10(thr_fdr);
tmp_fdr(:,ind_cl_TF) = sqrt(p_val_log_cl_raw{ind_AC}(ind_beh,ind_cl_ref(ind_cl_TF))); thr_fdr_adj = sqrt(-log10(thr_fdr));
tmp_fdr(tmp_fdr<thr_fdr_adj) = 0;

ind_pos = find(tmp_eff>0); ind_neg = find(tmp_eff<0);
tmp_eff_adj = NaN(length(ind_beh),length(temp_cl_id)); tmp_fdr_adj = zeros(length(ind_beh),length(temp_cl_id));
tmp_eff_adj(1,ind_pos) = tmp_eff(ind_pos); tmp_eff_adj(2,ind_neg) = tmp_eff(ind_neg);
tmp_fdr_adj(1,ind_pos) = tmp_fdr(ind_pos); tmp_fdr_adj(2,ind_neg) = tmp_fdr(ind_neg);

num_beh = 2; num_cl = length(temp_cl_id);
Czero = 0.01; Fscale = 50; y_space = 2;

Px = zeros(1,num_beh*num_cl); 
Py = zeros(1,num_beh*num_cl); 
Pz = zeros(1,num_beh*num_cl);
Pc = zeros(1,num_beh*num_cl);
count = 0;
for i=1:num_beh
    Px(count+1:count+num_cl) = 1:num_cl;
    Py(count+1:count+num_cl) = num_beh-i+1;
    Pz(count+1:count+num_cl) = fix(Fscale*tmp_fdr_adj(i,:))+Czero;
    Pc(count+1:count+num_cl) = tmp_eff_adj(i,:);
    count = count + num_cl;
end

figure; grid on;
scatter(Px,Py,Pz,Pc,'filled','MarkerEdgeColor','none');
y_max = num_beh*y_space;
ylim([0 y_max]); yticks(1:y_max); xticks(1:num_cl); xlim([0 num_cl]);
ind_cm = brewermap([],'RdYlBu'); 
ind_cm = ind_cm(end:-1:1,:); colormap(ind_cm); clim(ind_clim);
xticklabels(COI);

num_row = 4;
Px = zeros(1,num_row*num_cl); 
Py = zeros(1,num_row*num_cl); 
count = 0;
for i=1:num_row
    Px(count+1:count+num_cl) = 1:num_cl;
    Py(count+1:count+num_cl) = num_row-i+1;
    count = count + num_cl;
end
figure;
Pz_con = zeros(1,num_row*num_cl); 
Pz_con(num_cl+1) = fix(Fscale*1.5);
Pz_con(num_cl*2+1) = fix(Fscale*3);
Pz_con(num_cl*3+1) = fix(Fscale*4.5);
% Pz_con(num_cl*4+1) = fix(Fscale);
Pz_con = Pz_con+Czero;
scatter(Px,Py,Pz_con,'filled','MarkerEdgeColor','none','MarkerFaceColor','k');
ylim([0 y_max]); xlim([0 num_cl]);
