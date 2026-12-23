function step03_merge(cfg,out)
A=load(fullfile(cfg.run,'step02','labels.mat'),'labels');
[~,labels,changes]=merge_native_fragments(A.labels,cfg.spacingXYZum,cfg.merge);
originXYZ0=cfg.originXYZ0; spacingXYZum=cfg.spacingXYZum;
save(fullfile(out,'labels.mat'),'labels','originXYZ0','spacingXYZum','-v7');
writetable(changes,fullfile(out,'changes.csv'));
end
