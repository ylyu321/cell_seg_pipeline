function cfg=verify_pipeline(steps)
% Regression fixture only. The production stages never read reference labels.
if nargin<1, steps=0:9; end
cfg=pipeline_config('test','regression_v2');
base=fullfile(cfg.root,'test','runs','large_B');
cfg.cachedPredictions=base;
root=run_pipeline(cfg,steps);
if ismember(0,steps)
    M=load(fullfile(cfg.root,'data','metadata.mat'));
    for k=0:M.sizeXYZ(3)-1
        file=sprintf('C1%04d.tif',k);
        assert(isequal(imread(fullfile(root,'step00',file)),imread(fullfile(cfg.root,'test','B_XY_toolbox',file))));
    end
    disp('All B planes match');
end
refs={'bracket/clusters.mat','merged_gaps/clusters.mat','','refinement/watershed.mat',...
      'regularization/R3.mat','regularization/protrusions/trimmed.mat'};
for i=intersect(steps(:)',[2 3 5 6 7])
    A=load(fullfile(root,sprintf('step%02d',i),'labels.mat'),'labels');
    B=load(fullfile(base,refs{i-1}),'labels');
    assert(isequal(A.labels,B.labels),'Step %d differs at %d voxels',i,nnz(A.labels~=B.labels));
    fprintf('Step %d labels match exactly\n',i);
end
if ismember(4,steps)
    A=load(fullfile(root,'step04','seeds.mat'),'seeds','members');
    B=load(fullfile(base,'nuclear','seeds.mat'),'seeds','members');
    assert(isequal(A,B)); disp('Nuclear seeds match');
end
if ismember(8,steps)
    A=load(fullfile(root,'step08','meshes.mat'));
    B=load(fullfile(base,'regularization','protrusions','surfaces.mat'),'meshes','ids');
    assert(isequal(A.ids(:),B.ids(:)));
    for i=1:numel(A.ids)
        for layer=1:2
            a=A.meshes{i,layer}; b=B.meshes{4,i,layer};
            assert(isequal(a.faces,b.faces) && max(abs(a.vertices-b.vertices),[],'all')<1e-6,'Mesh mismatch');
        end
    end
    disp('Raw and smoothed meshes match within 1e-6 um');
end
end
