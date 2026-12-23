function step08_smoothing(cfg,out)
% Mesh coordinates in micrometers relative to the first voxel center.
A=load(fullfile(cfg.run,'step07','labels.mat'));
ids=double(A.targets(:));
[meshes,stats]=smooth_cell_meshes(A.labels,ids,cfg.spacingXYZum,cfg.smoothing);
save(fullfile(out,'meshes.mat'),'meshes','ids','stats','cfg','-v7.3');
writetable(stats,fullfile(out,'meshes.csv'));
end
