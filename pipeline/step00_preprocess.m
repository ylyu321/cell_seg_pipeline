function step00_preprocess(cfg,out)
root=cfg.root; method='toolbox';
M = load(fullfile(root,'data','metadata.mat'));
assert(strcmp(M.channelNames{1},'membrane'));
S = load_somite_tiff();
V = S.membrane;
clear S
assert(isa(V,'uint16') && isequal(size(V),M.sizeXYZ([2 1 3])));
p=cfg.preprocess.percentiles; tiles=cfg.preprocess.tiles; clipLimit=cfg.preprocess.clipLimit;
% Exact nearest-rank percentiles over the entire membrane volume.
counts = zeros(65536,1);
for z = 1:size(V,3)
    counts = counts + accumarray(double(reshape(V(:,:,z),[],1))+1,1,[65536 1]);
end
cum = cumsum(counts);
bounds = arrayfun(@(q) find(cum >= ceil(numel(V)*q/100),1)-1,p);
assert(diff(bounds)>0,'Degenerate intensity range.');
fprintf('Global limits: %d to %d\n',bounds);

ranges = zeros(size(V,3),2);
for z = 1:size(V,3)
    I = min(1,max(0,(double(V(:,:,z))-bounds(1))/diff(bounds)));
    J=adapthisteq(I,'NumTiles',tiles,'ClipLimit',clipLimit);
    assert(all(isfinite(J(:))) && min(J(:))>=0 && max(J(:))<=1);
    Y = uint16(round(65535*J));
    ranges(z,:) = [min(Y(:)) max(Y(:))];
    file = fullfile(out,sprintf('C1%04d.tif',z-1));
    imwrite(Y,file,'Compression','none');
    assert(isequal(imread(file),Y),'TIFF verification failed.');
    if mod(z,100)==0, fprintf('%d slices verified\n',z); end
end
orientation = 'XY, membrane, zero-based Z file suffix, native resolution';
save(fullfile(out,'settings.mat'),'M','orientation','p','bounds','tiles','clipLimit','ranges','method');
fprintf('Verified %d files, %d constant slices.\n',size(V,3),sum(ranges(:,1)==ranges(:,2)));
end
