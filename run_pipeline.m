function root=run_pipeline(cfg,steps)
% Run all stages, or e.g. run_pipeline(cfg,5:9) with saved upstream outputs.
if nargin<1, cfg=pipeline_config(); end
if nargin<2, steps=0:9; end
addpath(fullfile(cfg.root,'pipeline'),fullfile(cfg.root,'utils'),fullfile(cfg.root,'visualization'));
validateattributes(steps,{'numeric'},{'integer','vector','>=',0,'<=',9,'increasing'});
assert(~isempty(regexp(cfg.name,'^[A-Za-z0-9_-]+$','once')),'Invalid run name');
M=load(fullfile(cfg.root,'data','metadata.mat'));
d=dir(fullfile(cfg.root,'data',M.tiffFile));
assert(isscalar(d) && d.bytes==M.tiffBytes,'Missing or incomplete TIFF. Run git lfs pull.');
assert(cfg.timepoint==0 && M.t==0 && isequal(cfg.channels,[0 1]) && ...
    isequal(M.channelNames(:),{'membrane';'nuclei'}) && strcmp(cfg.source,M.tiffFile) && ...
    strcmp(cfg.sha256,M.tiffSHA256) && isequal(cfg.spacingXYZum,M.spacingXYZum(:)'));
assert(~isempty(cfg.box),'Set cfg.box to a padded XYZ ROI first.');
validateattributes(cfg.box,{'numeric'},{'size',[1 6],'integer','nonnegative'});
cfg.offsetXYZ0=cfg.box(1:3); cfg.sizeXYZ=cfg.box(4:6);
assert(all(cfg.sizeXYZ>=3) && all(cfg.offsetXYZ0+cfg.sizeXYZ<=M.sizeXYZ(:)'),'ROI outside TIFF');
cfg.originXYZ0=M.originXYZ0(:)'+cfg.offsetXYZ0;
if ~isempty(cfg.pointsXYZ1)
    pts=round(cfg.pointsXYZ1)-cfg.offsetXYZ0;
    assert(size(pts,2)==3 && all(pts>=1 & pts<=cfg.sizeXYZ,'all'),'Target outside ROI');
end
root=fullfile(cfg.root,'results',cfg.name);
if ~isfolder(root), mkdir(root); end
cfg.run=root;
stages={@step00_preprocess,@step01_cellpose,@step02_fusion,@step03_merge,...
        @step04_nuclei,@step05_watershed,@step06_regularization,@step07_protrusions,...
        @step08_smoothing,@step09_quality_control};
for i=steps(:)'
    dest=fullfile(root,sprintf('step%02d',i));
    if i>0, check_config(fullfile(root,sprintf('step%02d',i-1)),cfg); end
    if isfolder(dest)
        check_config(dest,cfg);
        fprintf('Using saved %s\n',dest);
        continue
    end
    % Publish only completed stages. Retain failed workspaces for diagnosis.
    work=tempname(root); mkdir(work);
    fprintf('Running %s in %s\n',func2str(stages{i+1}),work);
    save(fullfile(work,'config.mat'),'cfg');
    fid=fopen(fullfile(work,'config.json'),'w');
    fprintf(fid,'%s',jsonencode(cfg,'PrettyPrint',true)); fclose(fid);
    stages{i+1}(cfg,work);
    assert(~isfolder(dest),'Stage already published');
    movefile(work,dest);
end
end
function check_config(folder,cfg)
file=fullfile(folder,'config.mat');
assert(isfile(file),'Missing prerequisite in %s',folder);
saved=load(file,'cfg');
[~,stage]=fileparts(folder);
required={'settings.mat','nuclear/nuclei.mat','labels.mat','labels.mat','seeds.mat',...
          'labels.mat','labels.mat','labels.mat','meshes.mat','cells.csv'};
assert(isfile(fullfile(folder,required{1+sscanf(stage,'step%d')})),'Missing saved output in %s',folder);
assert(isequaln(saved.cfg,cfg),'Settings changed. Choose another cfg.name to preserve this run.');
end
