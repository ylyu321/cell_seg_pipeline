function step04_nuclei(params,out)
root=fullfile(params.run,'step01');
input=fullfile(root,'nuclear');
m=load(fullfile(params.root,'data','metadata.mat'));
cfg=jsondecode(fileread(fullfile(input,'settings.json')));
load(fullfile(input,'nuclei.mat'),'nuclei');
base=jsondecode(fileread(fullfile(root,'settings.json')));
assert(strcmp(cfg.sha256,m.tiffSHA256) && cfg.C==1 && cfg.t==0);
assert(isequal(size(nuclei),cfg.sizeXYZ([2 1 3])'));
assert(isequal(cfg.originXYZ0,base.originXYZ0-cfg.padXYZ));
s=cfg.spacingXYZum'; off=cfg.offsetXYZ0'; pad=cfg.padXYZ'; sz=base.sizeXYZ';
assert(isequal(s,m.spacingXYZum(:)'));
region=arrayfun(@(a,b) a+(1:b),pad,sz,'UniformOutput',false);
crop=@(V) V(region{2},region{1},region{3});
N=crop(nuclei);
ids=double(unique(nuclei(nuclei>0))); count=numel(ids);
assert(count>0,'No detected nuclei.');
opts=params.nuclei;
centers=zeros(count,3); seeds=zeros(size(nuclei),'uint32');
edge=false(count,1); fullCount=zeros(count,1); components=zeros(count,1);
seedSize=zeros(count,1); members=cell(count,1);
allIdx=find(nuclei);
byID=accumarray(double(nuclei(allIdx)),allIdx,[],@(ix){ix});
for i=1:count
    [y,x,z]=ind2sub(size(nuclei),byID{ids(i)});
    coords=[y x z]; coords=coords-min(coords,[],1)+1;
    mask=false(max(coords,[],1));
    mask(sub2ind(size(mask),coords(:,1),coords(:,2),coords(:,3)))=true;
    if ismatrix(mask), conn=8; else, conn=26; end
    cc=bwconncomp(mask,conn); components(i)=cc.NumObjects;
    fullCount(i)=numel(x);
    edge(i)=any(min([x y z])==1 | max([x y z])==cfg.sizeXYZ');
    c=mean([x y z],1); centers(i,:)=c+off;
    ax=arrayfun(@(v,step,n) max(1,ceil(v-opts.radiusUm/step)):min(n,floor(v+opts.radiusUm/step)),c,s,cfg.sizeXYZ','UniformOutput',false);
    [X,Y,Z]=meshgrid(ax{1},ax{2},ax{3});
    keep=((X-c(1))*s(1)).^2+((Y-c(2))*s(2)).^2+((Z-c(3))*s(3)).^2<=opts.radiusUm^2;
    ix=sub2ind(size(nuclei),Y(keep),X(keep),Z(keep));
    members{i}=ix; seedSize(i)=numel(ix);
    seeds(ix(seeds(ix)==0))=ids(i);
end
% Use individual seed memberships even if the display volume has collisions.
collisions=sum(seedSize)-nnz(seeds);
idx=crop(reshape(uint32(1:numel(nuclei)),size(nuclei)));
map=zeros(size(nuclei),'uint32'); map(idx)=1:numel(idx);
seedIdx=cellfun(@(ix) nonzeros(map(ix)),members,'UniformOutput',false);
visible=cellfun(@numel,seedIdx);
local=centers-base.offsetXYZ0'; rounded=round(local);
inside=all(rounded>=1 & rounded<=sz,2);
fprintf('Padded nuclei %d, centers inside %d, seeds touching %d, repeated seed voxels %d\n',count,nnz(inside),nnz(visible),collisions);
save(fullfile(out,'seeds.mat'),'seeds','centers','members','ids','opts','cfg','collisions');
cropCount=accumarray(double(N(N>0)),1,[max(ids),1]);
tag='merged_gaps';
A=load(fullfile(params.run,'step03','labels.mat'),'labels');
L=A.labels; assert(isequal(size(L),size(N)));
cells=double(unique(L(L>0))); nc=numel(cells);
% A single pass over foreground rather than a volume scan per cell/seed pair.
both=L>0 & N>0;
counts=accumarray([double(L(both)),double(N(both))],1,[max(cells),max(ids)]);
overlap=counts(cells,ids);
shared=zeros(nc,count);
for j=1:count
    seen=double(L(seedIdx{j}));
    hist=accumarray(seen(seen>0),1,[max(cells) 1]);
    shared(:,j)=hist(cells);
end
sizes=accumarray(double(L(L>0)),1,[max(cells) 1]);
masksizes=sizes(cells);
border=true(size(L)); border(2:end-1,2:end-1,2:end-1)=false;
boundary=ismember(cells,double(unique(L(border))));
assert(sum(masksizes)==nnz(L) && sum(overlap,'all')==nnz(both));
fractions=shared./seedSize';
links=shared>=opts.minShared & fractions>=opts.minFraction;
ctr=zeros(count,1);
q=rounded(inside,:); ctr(inside)=L(sub2ind(size(L),q(:,2),q(:,1),q(:,3)));
ncenters=sum(cells==ctr',2);
list=@(a) strjoin(string(a(:)')," ");
linkedIDs=strings(nc,1); found=strings(count,1);
for i=1:nc, linkedIDs(i)=list(ids(links(i,:))); end
for i=1:count, found(i)=list(cells(links(:,i))); end
C=table(cells,masksizes,boundary,ncenters,sum(links,2),linkedIDs,sum(overlap,2), ...
    'VariableNames',{'cellID','voxels','edge','centers','seedCount','seedIDs','nuclearVoxels'});
U=table(ids,centers(:,1),centers(:,2),centers(:,3),edge,components,fullCount, ...
    cropCount(ids),inside,ctr,seedSize,visible,sum(links,1)',found, ...
    'VariableNames',{'nucleusID','X1','Y1','Z1','paddedEdge','components26','fullVoxels','cropVoxels','centerInside','centerCell','seedSize','visibleSeed','cellCount','cellIDs'});
[ii,jj]=find(shared>0 | overlap>0); ix=sub2ind(size(shared),ii,jj);
P=table(cells(ii),ids(jj),shared(ix),fractions(ix),links(ix),overlap(ix),overlap(ix)./fullCount(jj), ...
    'VariableNames',{'cellID','nucleusID','seedVoxels','seedFraction','passes','nuclearVoxels','fractionOfFullNucleus'});
writetable(C,fullfile(out,[tag '_cells.csv']));
writetable(U,fullfile(out,[tag '_nuclei.csv']));
writetable(P,fullfile(out,[tag '_pairs.csv']));
fprintf('%s: cells zero/one/multiple %d %d %d, touching seeds zero/one/multiple %d %d %d\n',tag, ...
    nnz(C.seedCount==0),nnz(C.seedCount==1),nnz(C.seedCount>1),nnz(visible & U.cellCount==0),nnz(visible & U.cellCount==1),nnz(visible & U.cellCount>1));
N=U;
C.volumeUm3=C.voxels*prod(params.spacingXYZum);
C.oneToOne=false(height(C),1);
C.seedShared=false(height(C),1);
C.nuclearContainment=nan(height(C),1);
for i=1:height(C)
    matches=P(P.cellID==C.cellID(i) & P.passes==1,:);
    assert(height(matches)==C.seedCount(i));
    if isempty(matches), continue; end
    assert(isequal(sort(sscanf(C.seedIDs(i),'%d')),sort(matches.nucleusID(:))));
    matched=N(ismember(N.nucleusID,matches.nucleusID),:);
    C.seedShared(i)=any(matched.cellCount>1);
    if height(matches)==1
        C.oneToOne(i)=matched.cellCount==1 && matched.centerInside && matched.centerCell==C.cellID(i) && C.centers(i)==1;
        C.nuclearContainment(i)=matches.fractionOfFullNucleus;
    end
end
C.disconnectedNucleus=false(height(C),1);
for i=1:height(C)
    linked=P.nucleusID(P.cellID==C.cellID(i) & P.passes==1);
    C.disconnectedNucleus(i)=any(N.components26(ismember(N.nucleusID,linked))>1);
end
writetable(C,fullfile(out,'cell_review.csv'));
end
