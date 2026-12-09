% run_AS_activity_v2.m
% Final revision: runs the differential activity-score analysis of neurons with Matlab/AS_v2
% (AS_benchmark, AS_activity, AS_mode_agreement, AS_activity_compare) with the settings used in
% the paper, makes the dot plots and exports the effect-size/FDR/color tables for the R figure code.
% Run HY_EA_submission_4_pre_v2.m first. Sections are run interactively.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

%% AS benchmark
tic;
addpath(fullfile(fpath, "Analysis/Activity_score/AS_v2"));
assert(contains(which('AS_benchmark'), 'AS_v2'), 'AS_v2 is not first on the path')
fpath_AS_pre = [fpath '/Analysis/Activity_score/st_rf_' fname_post];
AS_opt = struct('min_cells_replicate', 3, 'thr_num_st', 20, 'thr_num_b', 15,...
    'as_dir',fpath_AS_pre,'meta_file',fname.meta,'st_file',fname.st_file); AS_benchmark
toc;
% AS_opt = struct('out_dir', "/path/to/test_run"); AS_benchmark            % write somewhere else
% AS_opt = struct('modes', "cell_ranksum"); AS_benchmark                    % one mode only (faster)
% AS_opt = struct('animal_alpha', 0.01, 'animal_grid', [0 0.5 0.75]); AS_benchmark
% AS_opt = struct('as_dir', "/path/to/other_scores"); AS_benchmark         % other score folder
% AS_opt = struct('ind_AP', 1); AS_benchmark                                % anterior cells only
% AS_opt = struct('subsample', "fraction"); AS_benchmark                    % per-animal subsampling

%% Compute/plot AS
fpath_AS_pre = [fpath '/Analysis/Activity_score/st_rf_' fname_post];
addpath(fullfile(fpath,"Analysis/Activity_score/AS_v2"));   % put the AS_v1 code first on the path
% fpath_out = [fpath,'/Analysis/Activity_score/AS_v1/results/' AS_ver];
fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results'];

% COI = 2290:2319; %VMH
% COI = [1578 1683 1686 1687 1787:1791 1810 1837:1844 1846 1848:1849 1851:1853,...
%     1861 1863 1864 1959 1961:1964 1971 2274 2276:2282 2287]; %ARH
% COI = [2328:2333 2337:2339 2364:2386]; %PVH
% COI = [1870:1916]; %MPOA_GABA_Hmx2
% COI = [2231:2262]; %MPOA_Glut_Hmx2

% COI = [1188:1237]; %MEA-BST Sox6
% COI = [1226:1228 1239:1247 1255 1260:1268 1281:1297 1301:1316 1384 1493:1502]; %BSTp_GABA

% GOI = 'rPRG_T_rPRG_H_IEG_Kim';
% GOI = 'IEG_Kim'; %IEG-3
% GOI = 'rPRG_T_dPRG_T'; %IEG-4
GOI = 'rPRG_T_rPRG_H_dPRG_T'; %IEG-6
Type_AS = 'AS_PCA_all';
% Type_AS = 'AS_noSCT_PCA';
% Type_AS = 'AS_SCT_PCA';
% Type_mode = 'cell_original'; type_FDR = "BH";   
Type_mode = "animal_ttest"; type_FDR = "none";
% Type_mode = 'cell_original'; type_FDR = "none";   
% Type_mode = "animal_ttest"; type_FDR = "BH";
cl_level = "cluster"; min_cells_rep = 3; thr_num_b = 15; 
% cl_level = "supertype"; min_cells_rep = 5; thr_num_b = 25; 
thr_p_val = 0.05; 
% thr_p_val = 0.01; 
thr_eff = 1; 

% R = AS_activity(GOI, Type_AS, Type_mode, 0.75, ...
%     'p_adjust', "BH", 'level', "cluster",'out_dir',fpath_out);
% R = AS_activity(GOI, Type_AS, Type_mode, 0.75,'p_adjust',"BH", 'level',"cluster");

% AS_name, mode, threshold are positional in AS_v1 (not name-value)
R = AS_activity(Type_AS, Type_mode, thr_eff, ...
    'p_adjust', type_FDR, 'alpha', thr_p_val, 'gene_sets', GOI, ...
    'level', cl_level, 'as_dir', fpath_AS_pre, 'out_dir', fpath_out, ...
    'meta_file', fname.meta, 'st_file', fname.st_file,...
    'min_cells_replicate', min_cells_rep, 'thr_num_b', thr_num_b);
% R = AS_activity(Type_AS, Type_mode, thr_eff, ...
%     'p_adjust', "none", 'alpha', thr_p_val, 'gene_sets', GOI, ...
%     'min_cells_replicate',5,'level', cl_level, 'out_dir', fpath_out);

% R = AS_activity("AS_noSCT_PCA", "animal_ttest", 0.75, 'p_adjust', "BH"); 

% R = AS_activity(Type_AS, Type_mode, 0.05, 'p_adjust', "none", 'gene_sets', GOI,...
%     'level',"cluster",'min_cells_replicate',3,'out_dir',fpath_out);

% AS_activity_plot(R, 'units', COI, 'type', "dotplot")       % AS_v1: units is name-value

%   R = AS_activity("AS_noSCT_PCA", "cell_original");                        % Glass's delta > 0.75, clusters
%   R = AS_activity("AS_SCT_PCA", "cell_ranksum", 0.2, 'level', "supertype");

%% Dotplots for Activity score - Part #1
% Type_mode = 'cell_original';
Type_mode = 'animal_ttest';
GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_PCA_all'; 
thr_con = 'glass1'; num_con = 'numst20_numb15'; clim_max = 4;
cl_level = 'cluster'; ref_cl_id = cl_act.id; ref_cl_id_label = cl_act.id_label;

% Type_mode = 'cell_original';
% % Type_mode = 'animal_ttest';
% GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_PCA_all'; 
% thr_con = 'glass1'; num_con = 'numst20_numb15'; clim_max = 4;
% cl_level = 'supertype'; ref_cl_id = st_act.id; ref_cl_id_label = st_act.id_label;

% Type_mode = 'cell_original';
% % Type_mode = 'animal_ttest';
% GOI = 'rPRG_T_rPRG_H_dPRG_T'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_noSCT_PCA'; 
% thr_con = 'glass0.75'; num_con = 'numst20_numb15'; clim_max = 4;
% cl_level = 'cluster'; ref_cl_id = cl_act.id; ref_cl_id_label = cl_act.id_label;

% Type_mode = 'cell_original';
% % Type_mode = 'animal_ttest';
% GOI = 'rPRG_T_rPRG_H_IEG_Kim'; AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_SCT_PCA'; 
% thr_con = 'glass0.75'; num_con = 'mincellrep5_numst20_numb15'; clim_max = 4;
% cl_level = 'cluster'; ref_cl_id = cl_act.id; ref_cl_id_label = cl_act.id_label;

% Type_mode = 'cell_original';
% AS_ver = ['st_rf_' fname_post]; Type_AS = 'AS_SCT_PCA'; GOI = 'rPRG_T_rPRG_H_IEG_Kim'; 
% thr_con = 'glass0.75'; num_con = 'mincellrep5_numst20_numb15'; clim_max = 4;
% cl_level = 'supertype'; ref_cl_id = st_act.id; ref_cl_id_label = st_act.id_label;

fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results'];
fpath_AS = [fpath_out '/All/' Type_AS,...
    '/' Type_mode '_' cl_level '_' thr_con '_' num_con '_as-' AS_ver '_gs-' GOI '/' ];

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

%% Part #2 (dotplot)
%cluster
% temp_cl_id = [1290 1297 1306 1227 1231]; clim_max = 3; %Fig_1
% temp_cl_id = [cl_sex_M;cl_sex_F]; clim_max = 3; %Fig_4
temp_cl_id = 2290:2319; %VMH (ED_Fig_14a)
% temp_cl_id = [1578 1683 1686 1687 1787:1791 1810 1837:1844 1846 1848:1849 1851:1853,...
%     1861 1863 1864 1959 1961:1964 1971 2274 2276:2282 2287]; %ARH (ED_Fig_14b)
% temp_cl_id = [2328:2333 2337:2339 2364:2386]; %PVH (ED_Fig_14c)
% temp_cl_id = [1870:1916]; %MPOA_GABA_Hmx2 (ED_Fig_14d)
% temp_cl_id = [2231:2262]; %MPOA_Glut_Hmx2 (ED_Fig_14e)
% temp_cl_id = [1281:1284 1289:1291 1296:1298 1301:1303 1304:1310,...
%     1198:1201 1203:1204 1219:1222 1226:1231 1235:1237, 1888:1903 1647:1650 1660:1662,...
%     1668:1677 2295:2300 2310:2313]; %Fig_6 
% temp_cl_id = [1500 1499 2256 1562 2212 1712 2262 1875 1261 1470 1873 1889,...
%     1903 2253 2334 1887 1469]; %Fig_3c (Attack_M)

% temp_cl_id = [1327:1329 1332:1334 1340:1342 1344:1346 1384 1391 1393 1394 1399 1401 1403 1405]; clim_max = 3; %CEA
% temp_cl_id = [2073:2098]; %AVPV_Glut
% temp_cl_id = [1226:1228 1239:1247 1255 1260:1268 1281:1297 1301:1316 1384 1493:1502]; %BSTp_GABA
% temp_cl_id = [1327:1340 1344:1362 1365 1367 1378 1379 1381 1383 1387 1391 1393 1407:1410]; %BSTa_GABA
% temp_cl_id = [1188:1237]; %MEA-BST Sox6
% temp_cl_id = [1281:1314]; %MEA-BST Lhx6 Nfib
% temp_cl_id = [1647:1682]; clim_max = 3; %AHN-SBPV-PVHd Prdm12
% temp_cl_id = [1683:1697]; clim_max = 3; %SBPV-PVa Six6 Satb2 Gaba
% temp_cl_id = [1698:1713]; clim_max = 3; %AHN Onecut3
% temp_cl_id = [1605:1618]; %SCH
% temp_cl_id = [1714:1786]; %ZI

%supertype
% temp_cl_id = 563:571; %VMH Glut
% temp_cl_id = [295:298, 337:426]; %Class id - 11
% temp_cl_id = [427:500]; %Class id - 12
% temp_cl_id = [501:543]; %Class id - 13
% temp_cl_id = [544:631]; %Class id - 14~16

ind_beh = [1 2 4 9 5 6 8]; 
% ind_beh = [1 2 4 5 6 8 9]; 
ind_clim = [-clim_max clim_max]; 

tmp = readtable([fpath '/Figures/scratch/Fig_3/csv/plot_palette_act.csv']);
color_ref_1 = table2cell(tmp(:,2));
tmp = readtable([fpath '/Figures/scratch/Fig_3/csv/plot_palette_inh.csv']);
color_ref_2 = table2cell(tmp(:,2));
color_ref = [color_ref_1(end:-1:1);color_ref_2];
ind_cm = hex2rgb(color_ref); 

temp_cl_id = intersect(temp_cl_id,ref_cl_id,'stable');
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

% figure;
% Pz_con = zeros(1,num_beh*num_cl); 
% Pz_con(num_cl+1) = fix(Fscale*1.5);
% Pz_con(num_cl*2+1) = fix(Fscale*3);
% Pz_con(num_cl*3+1) = fix(Fscale*4.5);
% % Pz_con(num_cl*4+1) = fix(Fscale);
% Pz_con = Pz_con+Czero;
% scatter(Px,Py,Pz_con,'filled','MarkerEdgeColor','none','MarkerFaceColor','k');
% ylim([0 y_max]); xlim([0 num_cl]);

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

%% AS_mode_agreement
addpath(fullfile(fpath,"Analysis/Activity_score/AS_v2"));   % put the AS_v1 code first on the path
fpath_AS_pre = [fpath '/Analysis/Activity_score/st_rf_' fname_post];

% fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results/AS_mode_agreement_cl'];
% o = {'level', "cluster", 'type_label', "rf", 'as_dir', fpath_AS_pre, 'meta_file', fname.meta, ...
%     'st_file', fname.st_file, 'min_cells_replicate', 3};          % same options as your AS_activity runs
% for s = ["AS_PCA_all", "AS_SCT_PCA_all", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"]
%     % AS_mode_agreement(s, 'activity', o, 'out_dir', fpath_out);
%     o = [o, {'contrasts', [1 2 4 5 6 8 9]}];
%     AS_mode_agreement(s, 'activity', o, 'out_dir', fpath_out, 'tag', "c7");
% end

fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results/AS_mode_agreement_st'];
o = {'level', "supertype", 'type_label', "rf", 'as_dir', fpath_AS_pre, 'meta_file', fname.meta, ...
    'st_file', fname.st_file, 'min_cells_replicate', 3};          % same options as your AS_activity runs
for s = ["AS_PCA_all", "AS_SCT_PCA_all", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"]
    % AS_mode_agreement(s, 'activity', o, 'out_dir', fpath_out);
    o = [o, {'contrasts', [1 2 4 5 6 8 9]}];
    AS_mode_agreement(s, 'activity', o, 'out_dir', fpath_out, 'tag', "c7");
end

%% Compare AS_activity results: part 1
% case #10 (AS_PCA_all / IEG-6 / cluster / glass1)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_vs_HVG_IEG_6_cl_animal_glass1";

%% case #11 (AS_PCA_all / IEG-6 / supertype / glass1)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_vs_HVG_IEG_6_st_animal_glass1";

%% case #12 (AS_PCA_all / IEG-6 / cluster / glass1 / animal_ttest_BH)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_BH_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_vs_HVG_IEG_6_cl_animal_glass1_BH";

%% case #13 (AS_PCA_all / IEG-6 / supertype / glass1 / animal_ttest_BH)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_BH_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_vs_HVG_IEG_6_st_animal_glass1_BH";

%% case #14 (AS_PCA_all / IEG-6 / cluster / glass1 / cell_original_none)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_rawp_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_rawp_vs_HVG_IEG_6_cl_animal_glass1";

%% case #15 (AS_PCA_all / IEG-6 / supertype / glass1 / cell_original_none)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_rawp_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_rawp_vs_HVG_IEG_6_st_animal_glass1";

%% case #12 (AS_PCA_all / IEG-6 / cluster / glass1 / animal_ttest_alpha0.01)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_alpha0.01_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_vs_HVG_IEG_6_cl_animal_glass1_alpha0.01";

%% case #13 (AS_PCA_all / IEG-6 / supertype / glass1 / animal_ttest_alpha0.01)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_alpha0.01_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_vs_HVG_IEG_6_st_animal_glass1_alpha0.01";

%% case #14 (AS_PCA_all / IEG-6 / cluster / glass1 / cell_original_alpha0.01)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass1_alpha0.01_rawp_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass1_alpha0.01_rawp_vs_HVG_IEG_6_cl_animal_glass1";

%% case #15 (AS_PCA_all / IEG-6 / supertype / glass1 / cell_original_alpha0.01)
Type_AS_1 = 'AS_PCA_all/cell_original_supertype_glass1_alpha0.01_rawp_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_st_cell_glass1_alpha0.01_rawp_vs_HVG_IEG_6_st_animal_glass1";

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

%% Load the results
load(fullfile(fpath_cmp,"compare_" + Type_tag,'C.mat'));
C.pairwise        % overall agreement (kappa, Jaccard, rho, counts)
C.by_contrast     % the same per contrast

%% case #1 (AS_SCT_PCA / IEG-7 / supertype)
Type_AS_1 = 'AS_SCT_PCA/cell_original_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_IEG_Kim';
Type_AS_2 = 'AS_SCT_PCA/animal_ttest_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_IEG_Kim';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_SCT_PCA_HVG_IEG_7_st_cell_glass_0.75_vs_HVG_IEG_7_st_animal_glass0.75";

%% case #2 (AS_SCT_PCA / IEG-7 / cluster)
Type_AS_1 = 'AS_SCT_PCA/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_IEG_Kim';
Type_AS_2 = 'AS_SCT_PCA/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_IEG_Kim';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_SCT_PCA_HVG_IEG_7_cl_cell_glass_0.75_vs_HVG_IEG_7_cl_animal_glass0.75";

%% case #3 (AS_noSCT_PCA / IEG-6 / supertype)
Type_AS_1 = 'AS_noSCT_PCA/cell_original_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_noSCT_PCA/animal_ttest_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_noSCT_PCA_HVG_IEG_6_st_cell_glass_0.75_vs_HVG_IEG_6_st_animal_glass0.75";

%% case #4 (AS_noSCT_PCA / IEG-6 / cluster)
Type_AS_1 = 'AS_noSCT_PCA/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_noSCT_PCA/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_noSCT_PCA_HVG_IEG_6_cl_cell_glass_0.75_vs_HVG_IEG_6_cl_animal_glass0.75";

%% case #5 (AS_noSCT_PCA / IEG-4 / supertype)
Type_AS_1 = 'AS_noSCT_PCA/cell_original_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_AS_2 = 'AS_noSCT_PCA/animal_ttest_supertype_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_noSCT_PCA_HVG_IEG_4_st_cell_glass_0.75_vs_HVG_IEG_4_st_animal_glass0.75";

%% case #6 (AS_noSCT_PCA / IEG-4 / cluster)
Type_AS_1 = 'AS_noSCT_PCA/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_AS_2 = 'AS_noSCT_PCA/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_noSCT_PCA_HVG_IEG_4_cl_cell_glass_0.75_vs_HVG_IEG_4_cl_animal_glass0.75";

%% case #7 (AS_PCA_all/ IEG-4 / cluster)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_4_cl_cell_glass_0.75_vs_HVG_IEG_4_cl_animal_glass0.75";

%% case #8 (AS_PCA_all / IEG-3 / cluster)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-IEG_Kim';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-IEG_Kim';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_3_cl_cell_glass_0.75_vs_HVG_IEG_3_cl_animal_glass0.75";

%% case #9 (AS_PCA_all / IEG-6 / cluster)
Type_AS_1 = 'AS_PCA_all/cell_original_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_AS_2 = 'AS_PCA_all/animal_ttest_cluster_glass0.75_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T';
Type_label = ["cell_original", "animal_ttest"];
Type_tag = "AS_PCA_all_HVG_IEG_6_cl_cell_glass_0.75_vs_HVG_IEG_6_cl_animal_glass0.75";
