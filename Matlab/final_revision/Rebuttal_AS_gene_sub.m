% Rebuttal_AS_gene_sub.m
% Final revision: support of the activity-score calls when the IEG set is subsampled
% (AS_subsample_support), run on the score files of
% R/final_revision/4_activity_score/Step_7_AS_IEG_subsampling.R. Set sub_dir to that folder.
%
% Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
% Kim et al., "Molecular and functional cell-type organization of the
% hypothalamus and extended amygdala".
% External data paths appear as placeholders ("path/to/...") - edit them to your local
% paths. Add Matlab/AS_v2 to the MATLAB path.

o = {'level', "cluster", 'meta_file', fname.meta, 'st_file', fname.st_file, 'min_cells_replicate', 3, ...
    'min_replicates', 2, 'thr_num_cl', 10, 'thr_num_st', 20, 'thr_num_b', 15, 'alpha', 0.05};
fpath_out = [fpath,'/Analysis/Activity_score/AS_v2/results/robustness/st_rf_F_xlarge_HVG'];
S = AS_subsample_support([fpath,'/Analysis/Activity_score/st_rf_F_xlarge_HVG_subsample_rPRG_T_rPRG_H_dPRG_T'], ...
    'activity', o, 'out_dir', fpath_out);
o = [o, {'contrasts', [1 2 4 5 6 8 9]}];
AS_subsample_support(sub_dir, 'activity', o, 'out_dir', fpath_out, 'tag', "c7");   % -> subsample_c7/
