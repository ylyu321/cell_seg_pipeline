function step09_quality_control(cfg,out)
% Validate measurement labels independently of the display mesh.
root=cfg.run;
A=load(fullfile(root,'step07','labels.mat'));
B=load(fullfile(root,'step06','labels.mat'));
W=load(fullfile(root,'step05','labels.mat'));
M=load(fullfile(root,'step03','labels.mat'));
L=A.labels;
assert(isa(L,'uint32') && isequal(size(L),cfg.sizeXYZ([2 1 3])));
assert(isequal(A.originXYZ0(:),cfg.originXYZ0(:)));
assert(isequal(unique(L),unique(M.labels)) && isequal(L>0,M.labels>0));
N=load(fullfile(root,'step01','nuclear','nuclei.mat'));
S=load(fullfile(root,'step04','seeds.mat'),'seeds','cfg');
ix=arrayfun(@(a,b) a+(1:b),S.cfg.padXYZ(:)',cfg.sizeXYZ,'UniformOutput',false);
N=N.nuclei(ix{2},ix{1},ix{3});
locked=N>0 | S.seeds(ix{2},ix{1},ix{3})>0;
border=true(size(L)); border(2:end-1,2:end-1,2:end-1)=false;
assert(isequal(L(locked|border),M.labels(locked|border)));
file=fullfile(root,'step04','cell_review.csv');
opts=setvartype(detectImportOptions(file),'seedIDs','string');
C=readtable(file,opts);
assert(isequal(C.cellID,double(unique(L(L>0)))));
C.target=ismember(C.cellID,A.targets);
C.reviewNucleus=~C.oneToOne | C.nuclearContainment<cfg.watershed.containment | C.disconnectedNucleus;
counts=@(V) accumarray(double(V(V>0)),1,[max(C.cellID) 1]);
before=counts(W.labels); after=counts(L); raw=counts(B.labels);
C.finalVolumeUm3=after(C.cellID)*prod(cfg.spacingXYZum);
C.trimDeltaVoxels=after(C.cellID)-raw(C.cellID);
C.deltaFromWatershedPct=100*(after(C.cellID)./before(C.cellID)-1);
assert(all(abs(C.deltaFromWatershedPct)<=100*cfg.regularization.limit+1e-9));
idx=find(L); groups=accumarray(double(L(idx)),idx,[],@(x){x});
for id=C.cellID'
    [y,x,z]=ind2sub(size(L),groups{id});
    region=L(min(y):max(y),min(x):max(x),min(z):max(z))==id;
    if ismatrix(region), conn=4; else, conn=6; end
    cc=bwconncomp(region,conn);
    assert(cc.NumObjects==1,'Disconnected ID %d',id);
end
T=readtable(fullfile(root,'step07','contacts.csv'));
lost=T(T.afterUm2==0,:);
C.lostContact=ismember(C.cellID,[lost.a;lost.b]);
writetable(C,fullfile(out,'cells.csv'));
writetable(lost,fullfile(out,'lost_contacts.csv'));
fprintf('%d labels, %d edge, %d targets, %d lost contacts\n',height(C),nnz(C.edge),nnz(C.target),height(lost));
review_slices(root,[],out);
end
