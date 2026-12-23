function step01_cellpose(cfg,out)
pipeline_python(cfg,out,'segment_membrane.py');
pipeline_python(cfg,out,'segment_nuclei.py');
meta=jsondecode(fileread(fullfile(out,'settings.json')));
axes={'XY','XZ','YZ'};
for k=1:3
    paths=dir(fullfile(out,axes{k},'*.tif'));
    assert(numel(paths)==cfg.sizeXYZ(4-k),'Unexpected mask count for %s',axes{k});
end
assert(isequal(cfg.sizeXYZ(:),meta.sizeXYZ(:)) && isequal(cfg.originXYZ0(:),meta.originXYZ0(:)));
end
