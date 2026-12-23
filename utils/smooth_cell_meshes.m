function [surfaces,stats]=smooth_cell_meshes(labels,ids,sp,options)
% Adapted from 5_cell_test/astec_surfaces.m. Shared vertices move together.
count=numel(ids);
surfaces=cell(count,2); P=[]; F=[]; id=[];
idx=find(labels);
groups=accumarray(double(labels(idx)),idx,[],@(x){x});
for k=1:count
    [y,x,z]=ind2sub(size(labels),groups{ids(k)});
    lo=min([y x z],[],1); hi=max([y x z],[],1);
    assert(all(lo>1 & hi<size(labels)),'Target %d touches the crop boundary',ids(k));
    a=labels(lo(1)-1:hi(1)+1,lo(2)-1:hi(2)+1,lo(3)-1:hi(3)+1)==ids(k);
    m=isosurface(single(a),.5);
    m.vertices=(double(m.vertices)+lo([2 1 3])-3).*sp;
    surfaces{k,1}=m;
    F=[F;double(m.faces)+size(P,1)];
    P=[P;m.vertices];id=[id;k*ones(size(m.faces,1),1)];
end
[V,~,ix]=unique(P,'rows');F=ix(F);V0=V;
n=size(V,1);e=F(:,[2 3 1]);
A=sparse(F(:),e(:),1,n,n);A=spones(A+A');
W=spdiags(1./sum(A,2),0,n,n)*A;
target=volumeGradient(V,F,id);
% Gentle Laplacian smoothing with simultaneous signed volume constraints.
for t=1:options.iterations
    V=V+options.rate*(W*V-V);
    for it=1:2
        [vol,G]=volumeGradient(V,F,id);
        delta=G*((G'*G)\(target-vol));
        V=V+reshape(delta,n,3);
    end
end
after=volumeGradient(V,F,id);
assert(max(abs(after./target-1))<1e-6)
off=0;shift=zeros(count,1); p95=shift; apexDrop=shift;
for k=1:count
    m=surfaces{k,1};r=ix(off+(1:size(m.vertices,1)));off=off+numel(r);
    m.vertices=V(r,:);surfaces{k,2}=m;
    d=vecnorm(V(r,:)-V0(r,:),2,2);
    shift(k)=max(d); p95(k)=prctile(d,95);
    apexDrop(k)=max(V0(r,3))-max(V(r,3));
end
stats=table(ids,abs(target),abs(after),shift,'VariableNames',{'cellID','Original_um3','Smoothed_um3','MaxShift_um'});
stats.P95Shift_um=p95; stats.ApexDrop_um=apexDrop;
end
function [v,G]=volumeGradient(V,F,id)
n=size(V,1);
a=V(F(:,1),:);b=V(F(:,2),:);c=V(F(:,3),:);
normal=cross(b-a,c-a,2)/6;
v=accumarray(id,sum(a.*normal,2),[max(id) 1]);
if nargout>1
    B=sparse(F(:),repmat((1:size(F,1))',3,1),1,n,size(F,1));
    G=vertcat(B*sparse((1:length(id))',id,normal(:,1)),B*sparse((1:length(id))',id,normal(:,2)),B*sparse((1:length(id))',id,normal(:,3)));
end
end
