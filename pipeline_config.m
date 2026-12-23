function cfg=pipeline_config(mode,name)
% XYZ boxes are [x0 y0 z0 width height depth] in the repository TIFF.
if nargin<1, mode='test'; end
mode=validatestring(mode,{'test','full'});
if nargin<2, name=[mode '_v1']; end
root=fileparts(mfilename('fullpath'));
M=load(fullfile(root,'data','metadata.mat'));
cfg.root=root; cfg.mode=mode; cfg.name=char(name);
cfg.source=M.tiffFile; cfg.sha256=M.tiffSHA256;
cfg.timepoint=M.t; cfg.channels=[0 1]; cfg.spacingXYZum=M.spacingXYZum(:)';
cfg.python=getenv('SOMITE_PYTHON');
if isempty(cfg.python)
    cfg.python=fullfile(getenv('HOME'),'miniconda3','envs','cellpose','bin','python');
    if ~isfile(cfg.python), cfg.python='python3'; end
end
cfg.box=[272 274 350 256 256 96];
cfg.pointsXYZ1=M.centersXYZ; % [] selects all interior cells above the fragment threshold
if strcmp(mode,'full')
    cfg.box=[]; % Set the padded ROI explicitly. Somite membership requires review.
    cfg.pointsXYZ1=[];
end
cfg.cachedPredictions=''; % Optional directory of matching Cellpose outputs
cfg.preprocess=struct('percentiles',[.5 99.5],'tiles',[8 8],'clipLimit',.01);
cfg.cellpose=struct('flow',.8,'cellprob',-2,'diameter',[],'pad',64,'minSize',15,...
    'nuclearPad',[48 48 18],'nuclearMin',100,'nuclearProb',0,'batch',4,'gpu',true);
cfg.fusion=struct('capUm',4,'sigmaUm',.6,'prominenceUm',.4,'weights',[1 1 1],'repair',true);
cfg.merge=struct('fragmentUm3',4,'gapUm3',.6,'gapShare',.8);
cfg.nuclei=struct('radiusUm',1,'minShared',3,'minFraction',.1);
cfg.watershed=struct('bandUm',1.5,'containment',.85,'penalty',.045);
cfg.regularization=struct('limit',.0099,'radiusUm',1.5,'passes',3,'sigmaUm',.6);
cfg.protrusions=struct('openingUm',.85,'distalUm',.48,'reachUm',1.2,'radiusUm',.54,...
    'maxUm3',3,'blurUm',.22,'contrast',0,'recipientUm2',.3,'protectUm2',.1);
cfg.smoothing=struct('iterations',30,'rate',.48);
end
