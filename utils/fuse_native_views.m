function [labels,votes,score,seeds] = fuse_native_views(views,spacingXYZ,opts)
% Native Y,X,Z labels. views are XY, XZ, YZ. IDs are only local to each plane.
s=spacingXYZ([2 1 3]); s=s(:)';
sz=size(views{1});
votes=zeros(sz,'uint8'); weight=zeros(sz,'single'); interior=weight;
for k=1:3
    V=views{k};
    assert(isequal(size(V),sz));
    votes=votes+uint8(V>0);
    order=[1 2 3;3 2 1;3 1 2];
    p=order(k,:);
    U=permute(V,p); D=zeros(size(U),'single');
    % Compute distances on a near-isotropic within-plane grid.
    rows=round((size(U,1)-1)*s(p(1))/s(p(2)))+1;
    [~,ix]=min(abs((1:size(U,1))'-linspace(1,size(U,1),rows)),[],1);
    back=round(linspace(1,rows,size(U,1)));
    for i=1:size(U,3)
        L=U(ix,:,i);
        edge=L==0;
        a=diff(double(L),1,1)~=0; b=diff(double(L),1,2)~=0;
        edge(1:end-1,:)=edge(1:end-1,:) | a;
        edge(2:end,:)=edge(2:end,:) | a;
        edge(:,1:end-1)=edge(:,1:end-1) | b;
        edge(:,2:end)=edge(:,2:end) | b;
        dist=min(opts.capUm,bwdist(edge)*s(p(2)));
        D(:,:,i)=dist(back,:);
    end
    % Missing detections abstain from boundary distance estimation.
    interior=interior+opts.weights(k)*ipermute(D,p);
    weight=weight+opts.weights(k)*single(V>0);
end
fg=votes>=2;
if isfield(opts,'repair') && opts.repair
    % Rescue only a single missing orthogonal plane between two detections.
    % Require one direct vote; never copy a neighboring plane's instance ID.
    for k=2:3
        dim=k-1; hit=views{k}>0;
        bracket=~hit & circshift(hit,1,dim) & circshift(hit,-1,dim);
        ix={':',':',':'}; ix{dim}=[1 sz(dim)]; bracket(ix{:})=false;
        fg=fg | (votes==1 & bracket);
    end
end
labels=zeros(sz,'uint32'); seeds=false(sz); score=zeros(sz,'single');
if ~any(fg(:)), return; end
sig=opts.sigmaUm./s;
% imgaussfilt3 sigma is specified in row, column, plane order (equal XY).
smooth=@(v) imgaussfilt3(v,sig,'Padding','replicate','FilterDomain','spatial');
score=smooth(interior.*fg)./max(eps('single'),smooth(weight.*fg));
score(~fg)=0;
seeds=imextendedmax(score,opts.prominenceUm,6) & fg;
cc=bwconncomp(fg,6);
for i=1:cc.NumObjects
    idx=cc.PixelIdxList{i};
    if ~any(seeds(idx))
        [~,at]=max(score(idx)); seeds(idx(at))=true;
    end
end
% Barrier above all foreground heights prevents bridging across background.
height=-score; height(~fg)=opts.capUm+1;
L=watershed(imimposemin(height,seeds,6),6);
L(~fg)=0;
% Split disconnected pieces explicitly; fill ridge sites by face neighbors only.
next=0;
for id=unique(L(L>0))'
    parts=bwconncomp(L==id,6);
    for j=1:parts.NumObjects
        next=next+1; labels(parts.PixelIdxList{j})=next;
    end
end
while any(fg(:) & labels(:)==0)
    need=fg & labels==0;
    best=-ones(sz,'single'); chosen=zeros(sz,'uint32');
    for dim=1:3
        for delta=[-1 1]
            other=circshift(labels,delta,dim);
            v=circshift(score,delta,dim);
            ix={':',':',':'}; ix{dim}=1+(delta<0)*(sz(dim)-1);
            other(ix{:})=0;
            take=need & other>0 & v>best;
            best(take)=v(take); chosen(take)=other(take);
        end
    end
    assert(any(chosen(:)),'Unreachable foreground');
    labels(need)=chosen(need);
end
assert(isequal(labels>0,fg));
end
