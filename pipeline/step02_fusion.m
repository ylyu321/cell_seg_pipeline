function step02_fusion(cfg,out)
root=fullfile(cfg.run,'step01');
meta=jsondecode(fileread(fullfile(root,'settings.json')));
assert(isequal(meta.originXYZ0(:),cfg.originXYZ0(:)));
off=meta.offsetXYZ0; sz=meta.sizeXYZ; rows=meta.localRows+1;
views=cell(1,3);
for k=1:3
    axes={'XY','XZ','YZ'}; fixed=4-k;
    V=zeros(sz([2 1 3])','uint16');
    for j=1:sz(fixed)
        plane=imread(fullfile(root,axes{k},sprintf('%04d.tif',off(fixed)+j-1)));
        assert(isa(plane,'uint16'));
        if k==1
            assert(isequal(size(plane),sz([2 1])')); V(:,:,j)=plane;
        elseif k==2
            assert(isequal(size(plane),[rows(end) sz(1)]));
            V(j,:,:)=reshape(plane(rows,:)',1,sz(1),sz(3));
        else
            assert(isequal(size(plane),[rows(end) sz(2)]));
            V(:,j,:)=reshape(plane(rows,:)',sz(2),1,sz(3));
        end
    end
    views{k}=V;
end
[labels,votes,score,seeds]=fuse_native_views(views,cfg.spacingXYZum,cfg.fusion);
save(fullfile(out,'labels.mat'),'labels','votes','seeds','score','-v7.3');
end
