function f=review_slices(root,xyz1,folder)
% xyz1 is one-based XYZ in the repository TIFF, not relative to the ROI.
A=load(fullfile(root,'step07','labels.mat'),'labels');
labels=A.labels;
cfg=jsondecode(fileread(fullfile(root,'step01','settings.json')));
if nargin<2 || isempty(xyz1), xyz1=cfg.offsetXYZ0+ceil(cfg.sizeXYZ/2); end
S=load_somite_tiff();
assert(isequal(double(S.originXYZ0(:))+cfg.offsetXYZ0(:),cfg.originXYZ0(:)));
p=xyz1(:)-cfg.offsetXYZ0(:);
assert(all(p>=1 & p<=cfg.sizeXYZ(:)));
idx=arrayfun(@(a,n) a+(1:n),cfg.offsetXYZ0,cfg.sizeXYZ,'UniformOutput',false);
Y=idx{2}; X=idx{1}; Z=idx{3};
ratio=cfg.spacingXYZum(3)/cfg.spacingXYZum(1);
f=figure('Color','w','Position',[40 40 1000 990],'Name','Final labels','Visible','off');
tiledlayout(3,3,'Padding','compact','TileSpacing','compact');
names={'XY','XZ','YZ'};
titles={'Raw membrane','Clusters on membrane','Clusters on nuclei'};
for r=1:3
    if r==1
        section=@(V) V(:,:,p(3));
        raw=@(V) V(Y,X,xyz1(3));
    elseif r==2
        section=@(V) squeeze(V(p(2),:,:)).';
        raw=@(V) squeeze(V(xyz1(2),X,Z)).';
    else
        section=@(V) squeeze(V(:,p(1),:)).';
        raw=@(V) squeeze(V(Y,xyz1(1),Z)).';
    end
    L=section(labels); A=double(raw(S.membrane)); B=double(raw(S.nuclei));
    H=size(L,1);
    if r>1, H=round((H-1)*ratio)+1; end
    sz=[H size(L,2)];
    L=imresize(L,sz,'nearest');
    edge=false(sz);
    edge(1:end-1,:)=L(1:end-1,:)~=L(2:end,:);
    edge(:,1:end-1)=edge(:,1:end-1) | L(:,1:end-1)~=L(:,2:end);
    for c=1:3
        if c<3
            I=(A-cfg.bounds(1))/diff(cfg.bounds);
        else
            lim=prctile(B(:),[1 99.5]);
            I=(B-lim(1))/max(1,diff(lim));
        end
        rgb=repmat(max(0,min(1,imresize(I,sz,'bilinear'))),1,1,3);
        if c>1
            for ch=1:3
                v=rgb(:,:,ch); v(edge)=double(ch~=1); rgb(:,:,ch)=v;
            end
        end
        nexttile; image(rgb); axis image; set(gca,'XTick',[],'YTick',[]);
        if r==1, title(titles{c},'Color','black'); end
        if c==1, ylabel(names{r},'Color','black'); end
    end
end
if nargin>2
    exportgraphics(f,fullfile(folder,'review.png'),'Resolution',120); close(f)
else
    f.Visible='on';
end
end
